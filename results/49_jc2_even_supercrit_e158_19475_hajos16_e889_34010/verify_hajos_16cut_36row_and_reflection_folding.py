"""Hajos stage. Independent finite census, gate and geometry checks. Python 3.9 stdlib."""
import ast
import hashlib
import itertools as it
import json
import math
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path


class CheckError(Exception):
    pass


def core_match(v):
    if not v:
        yield ()
        return
    for i in range(1, len(v)):
        for r in core_match(v[1:i]+v[i+1:]):
            yield ((v[0], v[i]),)+r



def core_ports(part):
    a, off = [], 0
    for length in part:
        for j in range(length):
            a.extend((off+j, off+j+1))
        off += length+1
    return a



def core_generators(part):
    a = core_ports(part)
    n = len(a)
    segments = []
    off = 0
    for k in part:
        segments.append(tuple(range(off, off+2*k)))
        off += 2*k
    g = []
    for j in range(1, n):
        if a[j] == a[j-1]:
            u = list(range(n))
            u[j], u[j-1] = u[j-1], u[j]
            g.append(u)
    for i, s in enumerate(segments):
        u = list(range(n))
        for j, k in zip(s, reversed(s)):
            u[j] = k
        g.append(u)
        if i and len(s) == len(segments[i-1]):
            u = list(range(n))
            for j, k in zip(s, segments[i-1]):
                u[j], u[k] = k, j
            g.append(u)
    return g



def core_dir(m):
    n = 2*m
    tab = {}
    for c in range(m):
        seq = [n, c]
        for j in range(1, m):
            seq.extend(((c-j) % n, (c+j) % n))
        seq.append((c-m) % n)
        for j, a in enumerate(seq):
            b = seq[(j+1) % len(seq)]
            tab[a, b] = (c, j, 0)
            tab[b, a] = (c, j, 1)
    return tab



def core_sample(v, limit):
    fac = math.factorial(v)
    stride=fac*6180339887//10000000000+1
    while math.gcd(stride,fac)!=1:
        stride+=1
    if limit >= fac:
        yield from it.permutations(range(v))
        return
    for z in range(limit):
        r = (stride*z) % fac
        pool, seq = list(range(v)), []
        for j in range(v-1, -1, -1):
            i, r = divmod(r, math.factorial(j))
            seq.append(pool.pop(i))
        yield seq



def core_sig(ports, emb, tab):
    group = {}
    for i in range(0, len(ports), 2):
        c, pos, side = tab[emb[ports[i]], emb[ports[i+1]]]
        group.setdefault(c, []).append((pos, i+side, i+1-side))
    sig = []
    for vals in group.values():
        vals.sort()
        for j, (_, b, _) in enumerate(vals):
            a = vals[j-1][2]
            sig.append((min(a,b),max(a,b)))
    return tuple(sorted(sig)), len(group)



def core_orbits(gens, uni, ids):
    n = 2*len(uni[0])
    es = list(it.combinations(range(n), 2))
    edge = {e:k for k,e in enumerate(es)}
    words = [bytes(edge[e] for e in pairs) for pairs in uni]
    maps = [bytes([edge[tuple(sorted((g[a],g[b])))] for a,b in es]+list(range(len(es),256))) for g in gens]
    index = {w:i for i,w in enumerate(words)}
    rep = [-1]*len(ids)
    for i in range(len(words)):
        if rep[i] != -1:
            continue
        todo = [i]
        rep[i] = i
        for j in todo:
            for pg in maps:
                k = index[bytes(sorted(words[j].translate(pg)))]
                if rep[k] == -1:
                    rep[k] = i
                    todo.append(k)
    return rep



def core_window(part, uni, ids, limit):
    ports = core_ports(part)
    v = 1+max(ports)
    rep = core_orbits(core_generators(part), uni, ids)
    common = bytearray([len(ports)//2])*len(uni)
    pool = list(core_sample(v, limit))
    for m in range(v//2, v+1):
        tab = core_dir(m)
        best = bytearray(len(uni))
        for emb in pool:
            s, c = core_sig(ports, emb, tab)
            j = rep[ids[s]]
            if c > best[j]:
                best[j] = c
        common = bytearray(map(min, common, (best[j] for j in rep)))
    return common



@lru_cache(None)
def core_species(n,p,q):
    if n == 0:
        return {(0,0):1} if p==q==0 else {}
    res = Counter()
    for s in range(1,n+1):
        k = s//2
        ff = math.factorial(s)
        patterns = [(k,k,0,1,ff)] if s%2 else [(k,k-1,0,0,ff//2),(k-1,k,0,0,ff//2)]
        if s%2==0 and s>=4:
            patterns.append((k,k,1,0,ff//s))
        for a,b,z,m,w in patterns:
            if p>=a and q>=b:
                for (zz,mm),v in core_species(n-s,p-a,q-b).items():
                    res[z+zz,max(m,mm)] += math.comb(n-1,s-1)*w*v
    return dict(res)



def core_hist(n,p,q):
    fac = math.factorial
    ways = fac(n)//((2**p)*fac(p)*fac(n-2*p))
    lift = (2**q)*fac(q)*fac(n-2*q)
    res = [0]*(n//4+3)
    for (z,m),v in core_species(n,p,q).items():
        res[z+2-m] += v*lift//ways
    res[0] = fac(n)-sum(res)
    return res



def core_paths(m, endpoint, labels):
    directions = core_dir(m)
    knives = {}
    for i in range(0,len(labels),2):
        a,b = endpoint[i:i+2]
        knives[a,b],knives[b,a] = (labels[i],labels[i+1]),(labels[i+1],labels[i])
    seg,closed = {},[]
    for c in range(m):
        arcs = sorted((j,a,b) for (a,b),(k,j,rev) in directions.items() if k==c and rev==0)
        hits = [i for i,(_,a,b) in enumerate(arcs) if (a,b) in knives]
        if not hits:
            closed.append(tuple(a for _,a,_ in arcs))
        for j,i in enumerate(hits):
            nxt = hits[(j+1)%len(hits)]
            tag = (knives[arcs[i][1:]][1],knives[arcs[nxt][1:]][0])
            route = [arcs[i][2]]
            k = (i+1)%len(arcs)
            while k != nxt:
                route.append(arcs[k][2])
                k = (k+1)%len(arcs)
            seg[tag],seg[tag[::-1]] = tuple(route),tuple(reversed(route))
    return seg,closed



def core_glue(m,r,el,er,labs,rabs,f):
    a, left = core_paths(m,el,labs)
    b, right = core_paths(r,er,rabs)
    off = 2*m+1
    out = list(left)+[tuple(x+off for x in c) for c in right]
    for (i,j),path in a.items():
        if i<j:
            other = b.get((f[j],f[i]))
            if other is None:
                return []
            out.append(path+tuple(x+off for x in other))
    return out



def core_verify(cycles,target,cap):
    if len(cycles)>cap or any(len(c)<3 or len(set(c))!=len(c) for c in cycles):
        return False
    flat = [tuple(sorted((c[i-1],x))) for c in cycles for i,x in enumerate(c)]
    return len(flat)==len(target) and set(flat)==target





def core_profile(uni,lib,n):
    edges=list(it.combinations(range(n),2))
    ids={e:i for i,e in enumerate(edges)}
    h=n//2
    freq=Counter()
    for pairs,val in zip(uni,lib):
        if val:
            for d in (1,2,3):
                for atom in it.combinations(sorted(ids[e] for e in pairs),d):
                    freq[atom,val]+=1
    ans=[]
    for d in (1,2,3):
        atoms=sorted(it.combinations(range(len(edges)),d),key=lambda row:row[::-1])
        for atom in atoms:
            ans.append(0)
            for j in range(1,h+1):
                ans.append(sum(freq[atom,k] for k in range(j,h+1)))
    return ans


def core_classify(red,blue,n):
    if set(red)&set(blue):
        return 0
    unseen=set(range(n))
    loops=0
    odd=0
    while unseen:
        comp={min(unseen)}
        while True:
            before=len(comp)
            for a,b in list(red)+list(blue):
                if a in comp or b in comp:
                    comp.update((a,b))
            if before==len(comp):
                break
        unseen-=comp
        m=sum(a in comp for a,b in list(red)+list(blue))
        if m==len(comp):
            loops+=1
        elif len(comp)%2:
            odd=1
    return loops+2-odd


def core_axis(D,E):
    # For each shore, first two ordered cuts are leaf->hinge and hinge->leaf.
    n=2*len(D)
    red={x:y for a,b in D for x,y in ((a,b),(b,a))}
    blue={x:y for a,b in E for x,y in ((a,b),(b,a))}
    P=[-1]*n
    count=0
    for i in range(n):
        if P[i]>=0:
            continue
        seq=[i,red[i]]
        while blue[seq[-1]]!=i:
            x=blue[seq[-1]]
            seq.extend((x,red[x]))
        z=len(seq)
        for axis in range(1,z,2):
            trial={u:seq[(axis-j)%z] for j,u in enumerate(seq)}
            ok=True
            for cuts in (D,E):
                a,b=cuts[0]
                c,d=cuts[1]
                if a in trial and {trial[a],trial[b]}=={c,d} and trial[b]!=c:
                    ok=False
            if ok:
                for u in seq:
                    P[u]=trial[u]
                count+=1
                break
        else:
            return (),0
    return tuple(P),count


def core_hinge(m,cuts,P):
    tab=core_dir(m)
    groups=[]
    owner={}
    for e in cuts:
        if e in owner:
            continue
        mate={P[x] for x in e}
        group=[u for u in cuts if u==e or set(u)==mate]
        for u in group:
            owner[u]=len(groups)
        groups.append(group)
    pos={}
    used={0}
    for j,e in enumerate(cuts[:2]):
        c=owner[e]
        leaf=next(b for a,b in tab if a==0 and tab[a,b][0]==c and b not in used)
        used.add(leaf)
        pos[e]=(leaf,0) if j==0 else (0,leaf)
    for e in cuts[2:]:
        c=owner[e]
        a,b=next((a,b) for a,b in tab if tab[a,b][0]==c and a not in used and b not in used)
        pos[e]=(a,b)
        used.update((a,b))
    ep=[];la=[]
    for group in groups:
        en=sum((list(pos[e]) for e in group),[])
        for flips in it.product((0,1),repeat=len(group)):
            if any(f and e in cuts[:2] for e,f in zip(group,flips)):
                continue
            lab=sum((list(e[::-1] if f else e) for e,f in zip(group,flips)),[])
            seg,_=core_paths(m,en,lab)
            if all(P[x]==y for x,y in seg):
                ep+=en
                la+=lab
                break
        else:
            raise CheckError("unrealized hinge pairing")
    return ep,la,len(groups)


def core_switch(a,b):
    # None is a cycle block; integer >=0 denotes excess of a NONcycle block.
    da=0 if a is None else 1+(a+1)//2
    db=0 if b is None else 1+(b+1)//2
    new=0 if a is None and b is None else 1+((a or 0)+(b or 0)+1)//2
    return -1+da+db-new


def core_blocks(edges):
    # Edge-equivalence via paths after removing a vertex: refine component edge sets
    # until no articulation remains. Independent of transfer formula.
    done=[]
    stack=[set(edges)]
    while stack:
        block=stack.pop()
        if not block:
            continue
        vertices={x for e in block for x in e}
        for v in vertices:
            unseen=vertices-{v}
            split=[]
            while unseen:
                comp={unseen.pop()}
                while True:
                    before=len(comp)
                    for x,y in block:
                        if v not in (x,y) and (x in comp or y in comp):
                            comp.update((x,y))
                    if before==len(comp):
                        break
                split.append({e for e in block if set(e)&comp})
                unseen-=comp
            if len(split)>1:
                stack.extend(split)
                break
        else:
            deg=Counter(x for e in block for x in e)
            beta=len(block)-len(deg)+1
            loss=0 if max(deg.values())==2 else 1+(sum(max(0,d//2-2) for d in deg.values())+1)//2
            done.append((beta,loss))
    return sorted(done)


def core_constraints(n,L,R,order):
    h=n//2
    es=list(it.combinations(range(n),2))
    ix={e:i for i,e in enumerate(es)}
    m=len(es)
    tables=[]
    for d in (1,2,3):
        off=sum(math.comb(m,i) for i in range(1,d))
        end=off+math.comb(m,d)
        size=math.prod(range(1,n-2*d,2))
        mx=[max(R[off*(h+1)+j:end*(h+1):h+1]) for j in range(h+1)]
        tables.append((off,size,mx))
    seq=[[] for x in order]
    for k,x in enumerate(order):
        for d,(off,D,mx) in enumerate(tables,1):
            for others in it.combinations(order[:k],2*d-1):
                for A in core_match((x,)+others):
                    ids=sorted(ix[tuple(sorted(e))] for e in A)
                    key=off+sum(math.comb(a,i+1) if a>=i+1 else 0 for i,a in enumerate(ids))
                    tst=tuple((h-j,D-L[key*(h+1)+j]) for j in range(1,h) if L[key*(h+1)+j]+mx[h-j]>D)
                    if tst:
                        priority=max((mx[j]-v)*10000//D for j,v in tst)
                        seq[k].append((-priority,A,off,tst))
        seq[k].sort()
    return seq


def core_replay(n,L,R,order,lt,rt):
    h=n//2
    E=list(it.combinations(range(n),2))
    ei={p:i for i,(x,y) in enumerate(E) for p in ((x,y),(y,x))}
    ch2=[math.comb(v,2) if v>=2 else 0 for v in range(len(E))]
    ch3=[math.comb(v,3) if v>=3 else 0 for v in range(len(E))]
    tests=core_constraints(n,L,R,order)
    rank={v:i for i,v in enumerate(order)}
    later={max((x,y),key=rank.get):min((x,y),key=rank.get) for x,y in lt}
    earlier={b:a for a,b in rt}
    nbs={x:y for a,b in rt for x,y in ((a,b),(b,a))}
    f=[-1]*n
    visits=0
    leaves=0
    def dive(k,unused):
        nonlocal visits,leaves
        visits+=1
        if k==n:
            leaves+=1
            return
        x=order[k]
        for y in unused:
            if y in earlier and earlier[y] in unused:
                continue
            if x in later and (y<f[later[x]] or nbs.get(y)==f[later[x]]):
                continue
            f[x]=y
            for _,A,off,tr in tests[k]:
                ids=sorted(ei[f[a],f[b]] for a,b in A)
                key=off+ids[0]
                if len(ids)>1:
                    key+=ch2[ids[1]]
                if len(ids)>2:
                    key+=ch3[ids[2]]
                if any(R[key*(h+1)+j]>threshold for j,threshold in tr):
                    break
            else:
                dive(k+1,unused-{y})
    dive(0,set(range(n)))
    return visits,leaves


# === END PRODUCTION CORE ===

def require(flag,msg):
    if not flag:
        raise CheckError(msg)

def test_target(m,r,el,er,la,ra,f):
    off=2*m+1
    base=set(it.combinations(range(off),2))|set(it.combinations(range(off,off+2*r+1),2))
    for shift,end in [(0,el),(off,er)]:
        for a,b in zip(end[::2],end[1::2]):
            base.remove(tuple(sorted((a+shift,b+shift))))
    u,v=dict(zip(la,el)),dict(zip(ra,er))
    edges={(u[i],off+v[f[i]]) for i in range(len(f))}
    require(len(edges)==len(f),'multiple physical edges')
    return base|edges



def test_rails():
    ident=list(range(16))
    f=[1,0,15,8,12,6,14,9,3,5,13,4,10,11,7,2]
    p=core_ports((8,))
    twins=[(j,j+1) for j in range(1,15,2)]
    inv={y:x for x,y in enumerate(f)}
    b=tuple(tuple(sorted((inv[x],inv[y]))) for x,y in twins)
    require(core_classify(twins,b,16)==5,"worst simple interface")
    for m,r,emb in [(4,4,[0,2,4,7,1,3,5,6,8]),(9,11,[0,1,2,8,3,7,5,4,6])]:
        el=[emb[i] for i in p]
        cs=core_glue(m,r,el,el,ident,ident,f)
        tar=test_target(m,r,el,el,ident,ident,f)
        require(len(cs)==m+r and core_verify(cs,tar,m+r),"P9 worst physical")
    for m,r,f in [(5,6,[0,4,2,3,1,5]),(10,12,[7,5,2,6,0,4,1,3])]:
        D=tuple(zip(range(0,len(f),2),range(1,len(f),2)))
        E=tuple(zip(f[::2],f[1::2]))
        P,com=core_axis(D,E)
        require(P and set(f[:4])!=set(range(4)) and (f[1]>=4 or f[2]>=4),"old hinge genuinely mixed")
        el,la,g=core_hinge(m,D,P)
        er,ra,k=core_hinge(r,E,P)
        ii=list(range(len(f)))
        cs=core_glue(m,r,el,er,la,ra,ii)
        tar=test_target(m,r,el,er,la,ra,ii)
        require(g+k==len(D)+com and len(cs)==m+r-com and core_verify(cs,tar,m+r-com),"physical mixed hinge")
    fcount=0
    D=((0,1),(2,3),(4,5))
    for f in it.permutations(range(6)):
        if set(f[:4])==set(range(4)):
            continue
        E=tuple(zip(f[::2],f[1::2]))
        P,c=core_axis(D,E)
        require(P and all(P[P[x]]==x and x!=P[x] for x in range(6)),"all mixed 6-label axes")
        fcount+=1
    require(fcount==672,"6-label mixed count")
    for k in (1,2,6):
        graph=test_graph(k)
        vals=[core_blocks(g) for g in graph]
        bounds=[sum(b-d for b,d in v) for v in vals]
        require(vals[0]==[(5,2),(5,2)] and vals[1:]==[[(9,2)],[(9,2)]] and bounds==[6,7,7],"nonoptimal minimum C")


    for jump in (2,3,5):
        vals=[sum(b-d for b,d in core_blocks(g)) for g in test_graph(1,jump)]
        require(vals==[4*jump+2,4*jump+3,4*jump+3],"growing degree instance")


def test_graph(k,jump=1):
    G=set()
    for off in (0,100):
        for j,(a,b) in enumerate([(0,1)]*(2*jump)+[(0,2)]*(2*jump+1)+[(1,2)]):
            route=[a+off]+[off+3+j*k+p for p in range(k)]+[b+off]
            G.update(tuple(sorted(e)) for e in zip(route,route[1:]))
    return [G|set(J) for J in [((0,1),(100,101)),((0,100),(1,101)),((0,101),(1,100))]]


def test_smoke():
    import struct
    uni=list(core_match(tuple(range(8))))
    ids={s:k for k,s in enumerate(uni)}
    for pt,expected,tail in [
        ((3,1),'45ad1a5d3d9c609b0acf9ff253f4126534e7e9c4536704d8b4c876d64848bd3a','f7406737e57d4c0ef72c3409377dbe91a597981686ed0942b33439484a15eaa6'),
        ((2,2),'d7c56994901202a30b93a4b0efe81a9e06cad237bdba5cef05a26ec0f4b7876c','b524177485aed6e26b6a443c6097517f707857d18dbe5351ca545a9783773f7c')]:
        lib=core_window(pt,uni,ids,128)
        require(hashlib.sha256(lib).hexdigest()==expected,"independent small matching library")
        vec=core_profile(uni,lib,8)
        wire=struct.pack("<"+"i"*len(vec),*vec)
        require(hashlib.sha256(wire).hexdigest()==tail,"independent all single/double/triple tails")

def test_probe(name,z):
    uni=list(core_match(tuple(range(6))))
    ids={s:i for i,s in enumerate(uni)}
    p=core_ports((3,))
    d=core_dir(4)
    if name=='match':
        return list(z['core_match'](tuple(range(6))))
    if name=='ports':
        return z['core_ports']((3,2,1))
    if name=='generators':
        return z['core_generators']((2,1,1))
    if name=='dir':
        return sorted(z['core_dir'](4).items())
    if name=='sample':
        return [list(z['core_sample'](5,9)),list(z['core_sample'](3,6))]
    if name=='sig':
        return [z['core_sig'](p,e,d) for e in core_sample(4,24)]
    if name=='orbits':
        return z['core_orbits'](core_generators((2,1)),uni,ids)
    if name=='window':
        return [bytes(z['core_window'](pt,uni,ids,9)).hex() for pt in ((3,),(2,1),(1,1,1))]
    if name=='species':
        return [sorted(z['core_species'](8,p,q).items()) for p in range(5) for q in range(5)]
    if name=='hist':
        return [z['core_hist'](8,p,q) for p in range(1,4) for q in range(1,4)]
    el=[0,2,3,4]
    if name=='paths':
        sg,closed=z['core_paths'](4,el,[0,1,2,3])
        return sorted(sg.items()),closed
    if name=='glue':
        return [z['core_glue'](4,4,el,el,list(range(4)),list(range(4)),f) for f in [(0,1,2,3),(1,3,2,0)]]
    if name=='verify':
        tri={(0,1),(0,2),(1,2)}
        return [z['core_verify'](c,g,n) for c,g,n in [([(0,1,2)],tri,1),([(0,1,2)]*2,tri,2),
                ([(0,1,2)],tri,0),([(0,1,0,2)],{(0,1),(0,2)},2),([(0,1,2)],{(0,3),(0,2),(1,2)},1)]]

    if name=='profile':
        return z['core_profile'](uni,[1,2,3]*5,6)
    if name=='classify':
        return [z['core_classify']([(0,1),(2,3)],bl,6) for bl in ([(0,1)],[(1,2),(0,3)],[],[(4,5)])]
    if name=='axis':
        D=((0,1),(2,3),(4,5))
        return [z['core_axis'](D,tuple(zip(f[::2],f[1::2]))) for f in it.permutations(range(6))]
    if name=='hinge':
        D=((0,1),(2,3),(4,5))
        return [z['core_hinge'](6,D,P) for P in ((1,0,3,2,5,4),(3,2,1,0,5,4),(5,4,3,2,1,0))]
    if name=='switch':
        return [z['core_switch'](x,y) for x in [None,0,1,2,3] for y in [None,0,1,2,3]]
    if name=='blocks':
        return [z['core_blocks'](g) for g in test_graph(1)+[{(0,1),(1,2),(0,2),(2,3),(3,4),(2,4)}]]
    if name in ("constraints","replay","dive"):
        n=6
        h=3
        testlib=[1,3,3,3,3,3,2,2,3,0,1,0,2,3,3]
        hist=core_profile(uni,testlib,n)
        order=[2,3,1,5,0,4]
        if name=="constraints":
            return z["core_constraints"](n,hist,hist,order)
        candidates=[]
        for side in (hist,[0]*len(hist)):
            candidates.append(z["core_replay"](n,side,hist,order,[(2,3)],[(1,2)]))
        return candidates
    raise CheckError("unknown probe "+name)


CASES={
    'match': [('for i in range(1, len(v)):','for i in range(2, len(v)):'),('((v[0], v[i]),)+r','((v[0], v[0]),)+r')],
    'ports': [('off += length+1','off += length'),('a.extend((off+j, off+j+1))','a.extend((off+j+1, off+j))')],
    'generators': [('if a[j] == a[j-1]:','if a[j] != a[j-1]:'),('if i and len(s) == len(segments[i-1]):','if i and len(s) < len(segments[i-1]):')],
    'dir': [('seq.append((c-m) % n)','seq.append((c-m+1) % n)'),('tab[b, a] = (c, j, 1)','tab[b, a] = (c, j, 0)')],
    'sample': [('(stride*z) % fac','((stride+1)*z) % fac'),('seq.append(pool.pop(i))','seq.append(pool.pop(-i-1))')],
    'sig': [('a = vals[j-1][2]','a = vals[j-1][1]'),('tuple(sorted(sig)), len(group)','tuple(sorted(sig)), len(ports)//2')],
    'orbits': [('for pg in maps:','for pg in maps[:1]:'),('todo.append(k)','todo.extend(())')],
    'window': [('for emb in pool:','for emb in pool[:1]:'),('bytearray(map(min, common,','bytearray(map(max, common,')],
    'species': [('ff//s))','ff//(s+1)))'),('max(m,mm)] +=','min(m,mm)] +=')],
    'hist': [('res[z+2-m] +=','res[z+1-m] +='),('fac(n)-sum(res)','sum(res)')],
    'paths': [('closed.append(tuple(a for _,a,_ in arcs))','closed.append(tuple(a for _,a,_ in arcs[1:]))'),('route.append(arcs[k][2])','route.append(arcs[k][1])')],
    'glue': [('off = 2*m+1','off = 2*m'),('path+tuple(x+off for x in other)','path+tuple(x+off for x in reversed(other))')],
    'verify': [('len(cycles)>cap','len(cycles)>=cap'),('and set(flat)==target','or set(flat)==target')],
    'profile':[('for d in (1,2,3):\n                for atom','for d in (1,2):\n                for atom'),('ans.append(0)','ans.append(1)')],
    'constraints':[('D-L[key*(h+1)+j]','D+1-L[key*(h+1)+j]'),('for d in (1,2,3):\n        off=sum','for d in (1,2):\n        off=sum')],
    'replay':[('return visits,leaves','return visits+1,leaves'),('for x,y in lt}','for x,y in lt[:0]}')],
    'dive':[('if y in earlier and earlier[y] in unused:','if y in earlier and earlier[y] not in unused:'),('leaves+=1','leaves+=2')],
    'classify':[('loops+=1','loops+=2'),('return loops+2-odd','return loops+2')],
    'axis':[('count+=1','count+=2'),('and trial[b]!=c','and trial[b]==c')],
    'hinge':[('return ep,la,len(groups)','return ep,la,len(groups)+1'),('ep+=en','ep+=en[::-1]')],
    'switch':[('return -1+da+db-new','return da+db-new'),('(a+1)//2','a//2')],
    'blocks':[('done.append((beta,loss))','done.append((beta+1,loss))'),('max(deg.values())==2','max(deg.values())>=2')],
}

def test_digest(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode('ascii')).hexdigest()


def test_mutate(source):
    core=source.split('# === END PRODUCTION CORE ===')[0]
    ft=ast.parse(core)
    defnames={e.name for e in ast.walk(ft) if isinstance(e,ast.FunctionDef)}
    allf={e.name for e in ast.walk(ast.parse(source)) if isinstance(e,ast.FunctionDef)}
    require(allf-defnames=={k for k in allf if k.startswith('test_')}|{'main','require'},'undeclared production section')
    require(defnames=={'core_'+k if k!='dive' else k for k in CASES},'all production functions named')
    for key,cases in CASES.items():
        owner='core_'+key if key!='dive' else key
        fn=next(e for e in ast.walk(ft) if isinstance(e,ast.FunctionDef) and e.name==owner)
        body=ast.get_source_segment(core,fn)
        want=TEST_HASH[key]
        require(test_digest(test_probe(key,globals()))==want,'baseline probe '+key)
        require(len({a for a,b in cases})>=2,'two distinct anchors')
        for old,new in cases:
            require(core.count(old)==1 and body.count(old)==1,'anchor '+owner+'/'+old)
            corrupt=core.replace(old,new)
            env={'require':require}
            exec(compile(corrupt,'<semantic mutation>','exec'),env)
            env['CheckError']=CheckError
            try:
                require(test_digest(test_probe(key,env))==want,'semantic discrepancy '+key)
            except CheckError:
                continue
            raise CheckError('undetected mutation '+owner+': '+old)


TEST_HASH={
'constraints':'1d32114474bc8795fcebadcd3f035234279e8087a8ce5e8bde26bd3f7469ccbe',
'replay':'40f0e2a1caa69a0d2c0fc18292b5f62782669b87cc654165175adc340ca6002f',
'dive':'40f0e2a1caa69a0d2c0fc18292b5f62782669b87cc654165175adc340ca6002f',
'match':'6b5dd69e111735e76a0c62deebd6439ab1fc457b8ecc22193b7b7b927a766c15',
'ports':'bb7814f06765d3f7b1ba34805c55fe66902435503895f33f3c070b89c3454b6e',
'generators':'b7290a65556dc4ea76d301f4898681527108eab48cc9ae955ac94e5c7b15fae2',
'dir':'49cf2f7a4ede9efb1972a4e2e7bd0cc7467750c8ea7bf213fa4b6d72fd1ff278',
'sample':'f81d34d8d3bde8828f0fef6ae6e62a6427877cf98fd28816fc221f8969ac2f32',
'sig':'c8c2899b2cbc53c4daf205f8780a0cc01ef2b8cb4338aa7b82c1acc176deb93e',
'orbits':'dc42bc332a1a10cc64e95a00a22de25d33aa2b3487bbecf91350b43b1b2b0e33',
'window':'f845b79bddce2c201ba2d0a821f443e7a4b1e2b90cc861954c160339b1a32927',
'species':'bfd542c759ed44f0b66134ba519eee19a48e78ee729a4a3e5e5e6ccb352aec9a',
'hist':'b84a02b017d1b7ff4a67a7d0dcaf03315e6723a636ba0675c3e09eb2e93cc46b',
'paths':'84a1c67b24bf5e86d0ea20a16e9b653fb8c5f0fd493a7dc313f98309d9afde83',
'glue':'d5f58b4f84402ada1acc255ef55ad5d0fc1b12c9b15057e411b784b94caf2f65',
'verify':'df67e93a0fafad9a1fcff61114c15cfaff9e54579706a2aaee73cd0f8f85faac',
'profile':'a47790ef7d77c84a99b4e6a522df04073fc7d3c3713d51730ffa497bcfb1a377',
'classify':'16ce224ee67fdff39ba0baaa43eaaddee8a167fb62762cda733973d0044b465d',
'axis':'f9a709ed754b39384cf0539f2d33263c7e176ca6b98beb19bbfb7466e14dffde',
'hinge':'be44f255ef2f5cd9cef4d00b1b6d644a368b07eb1ff33ba09790c7c8efc4b887',
'switch':'3b827c90870109848a6224d9dd7a3cc736454747d0814a5e24cd64475c4a0d6e',
'blocks':'068b97d510399d3c4a97785dc4715951a3df159beb24e7911911a8f869c93d6f',
} 
def test_species_direct():
    n=8
    for p,q in it.product(range(5),repeat=2):
        red={tuple((2*j,2*j+1)) for j in range(p)}
        hist=[0]*5
        for ww in it.combinations(range(n),2*q):
            for br in core_match(ww):
                blue=set(br)
                if blue&red:
                    hist[0]+=1
                    continue
                left=set(range(n))
                z=0
                mixed=0
                while left:
                    g={min(left)}
                    while True:
                        old=len(g)
                        for a,b in red|blue:
                            if a in g or b in g:
                                g.update((a,b))
                        if len(g)==old:
                            break
                    left-=g
                    re=sum(a in g for a,b in red)
                    be=sum(a in g for a,b in blue)
                    if len(g)==re+be:
                        z+=1
                    elif re==be:
                        mixed=1
                hist[z+2-mixed]+=1
        l=(2**q)*math.factorial(q)*math.factorial(n-2*q)
        require(core_hist(n,p,q)==[x*l for x in hist],'species direct')


def test_format(source):
    require(not source.startswith('\ufeff') and '\r' not in source and source.endswith('\n'),'UTF8 LF')
    require(max(len(s.encode('utf-8')) for s in source.splitlines())<=240,'width')
    tree=ast.parse(source,feature_version=(3,9))
    bad=(ast.Assert,ast.Div)
    for t in ast.walk(tree):
        require(not isinstance(t,bad) and not isinstance(getattr(t,'value',None),float),'float/div/statement')
        require(getattr(t,'attr','')!='bit_count' and type(t).__name__!='Match','compatibility')
        if isinstance(t,ast.BinOp) and isinstance(t.op,ast.Pow):
            require(not isinstance(t.right,ast.UnaryOp),'negative power')



CERT="""LIB 22211 36d9ab003d185cdd537fc8273a706997722bd769c3fdd16101b13e35e39fe413 08f7c99f21b69e53303c0570fd669ccfac504e840300d6051bebe05cd742fc95
LIB 32111 57a86604000d1a19eddafeafa04aef6f082d42f7f47d4610e3109172022f67ed f4e5cab1b90b24a78cb8be6ee9e1904f7012c3f469ab24a05365ccdeb3babde8
LIB 41111 06959c3acfe431bd36a72df4d72544e543b8c94aa415f84868bfdbcc5f381065 47799d72fb0ba4135040bf8e6fc84493f87e813a996daf81fe2d363ac0c82913
LIB 2222 916bc128d46b908bb0577167aa9d319611866588c99f13c8a850b2e74152a048 f7d1f87c40763e5063424325780880a7385bb1f047602029c0d765015bf41d57
LIB 3221 2f95db07c2ec9046a32257c4b3bf67b5efec960d74e5c857dd970dfa80fd3600 969e40abab4a83fbceecc8314592e8308bc7d519798a40c1af516a53560e7a88
LIB 3311 ff0e685053b47ac23cb9a538470ab1f922a1bb9f12d46fab867011855fed80e8 f47a69aa6d1fe3702274f3a45c75aabe78561cf058a1f0a0a02cba343cfd6faf
LIB 4211 4659c7e9a575290c264b0937cbc83b658139bae658114c2fa6c96a13ac7b296e e8947aaa9e0b3769486ffcc473ab3db80c00d9363b561e48a9d10b11dae93528
LIB 5111 49ee05459175805c6be2bbeb5d925fb6c8bd7d21fe4483252c3a07ac0c925bbe f68ec5af0c4aa13b50825a6a42f739490fe983ee916157ee06a073944e91c430
LIB 332 655d3bfe0cae23359e94b067c931e61d701bb19c588a929ec0ca6af087274375 36a580b0560f61f5ff14e67a146f8b434daab95ef08fadca0cb868ae63c5cbd6
LIB 422 8b4369b8c3ec6187be922bb7afd3b35f687cf0af0b4ddad1b8d29d59fa3be4f4 c1a31300f5d35300d9182cd98cc4a5a74223a790d2eb7cb6f0cccc0ca81ad62c
LIB 431 d1a0408c1dda7edd3ae7a90b5c60477df23ed501bdb6e1f4521af546e9c2c58f 19359e4d12aba7dff28986737341c3f435caba4197f6517c33729967640c9d81
LIB 521 2bb8329e986649f062abf0d818ae71e246f325911ad5fdfc96b9ed32622e0f1d afa31a75b7be9225749cb27f5e0f44fb74cd1d2a9390e7c7e5911751b254dd2f
LIB 611 f870df6ba541e78d6e53b0941061f77c805be60d040be8a75435c6265fd7b4fc 4807224fc392fc722fe69e85eff9728d89b8299d947774cbef50b270f5e9b974
LIB 44 df71e2374e908efa022d2437d7626c89e723b54f25acf2ce955cfc4f48c26b0a c51d9af06154cdc71585ba1e4dece90e27cc4eddec2c8c91180042cfbfbbdaaa
LIB 53 74359a3be46387010ba83307dcd11c3a45b356401c1e083b99a8698f408ba457 f3bab9ea5ecdb3e01d1993c01bebd2e5f3e3bc594e6342e0f596827ddd2399a5
LIB 62 a291d583b454d6756fb06a290e4bf0514aa2898709a422bb36b8b366cdc62372 88fd1b64a783cf10c383dbd57af0ad8d8c4294ba36de68578794f5936459dd6b
LIB 71 c447ab54db5fe3c844513acb42f71b4db97c42efc2a985c70b36ad1217dc1b46 6b6887a55e674f02b68d9e6fb5907ba1e723577f7c6eabcfd926c90812f49509
LIB 8 4590a7a5fd2b41b8d5722ce22c32a8788b9a74399dbacc8ea78fbaaee71ee8a1 62f507de081159e6fd42550894019ffaf12ab1b4250487ec73dd32563add23bc
PAIR 22211 8 1753 CLOSED 1203456789bacdef
PAIR 32111 8 439 CLOSED 1203456798abcdef
PAIR 41111 8 981 CLOSED 1203894576abcdef
PAIR 2222 2222 1993 CLOSED 0123456789bacdfe
PAIR 2222 3221 42249 CLOSED 0123456789bacdfe
PAIR 2222 3311 23505 CLOSED 0123456789bacdfe
PAIR 2222 4211 51934 CLOSED 0123456789bacdfe
PAIR 2222 5111 5555 CLOSED 0123456789abcdfe
PAIR 2222 332 1075 CLOSED 0123456789bacdfe
PAIR 2222 422 1336 CLOSED 0123456789bacdfe
PAIR 2222 431 2418 CLOSED 0123456789bacdfe
PAIR 2222 521 1594 CLOSED 0123456789bacdfe
PAIR 2222 611 815 CLOSED 0123456789bacdfe
PAIR 2222 44 59 CLOSED 0123456789abcdfe
PAIR 2222 53 179 CLOSED 0123456789bacdfe
PAIR 2222 62 178 CLOSED 0123456789bacdfe
PAIR 2222 71 301 CLOSED 0123456789bacdfe
PAIR 2222 8 1079 CLOSED 1203456789bacdfe
PAIR 3221 3221 13837 CLOSED 6789ef012345abdc
PAIR 3221 3311 11265 CLOSED 6789ef012345abdc
PAIR 3221 4211 13501 CLOSED 6789ef012345abdc
PAIR 3221 5111 943 CLOSED 6789ef012345abdc
PAIR 3221 332 627 CLOSED 6789efabcd012354
PAIR 3221 422 808 CLOSED 6789efabcd012354
PAIR 3221 431 708 CLOSED 6789efabdc012354
PAIR 3221 521 873 CLOSED 6789efabcd012354
PAIR 3221 611 631 CLOSED 6789efabcd012354
PAIR 3221 44 43 CLOSED 6789efabcd012345
PAIR 3221 53 47 CLOSED 6789efabcd012354
PAIR 3221 62 34 CLOSED 6789efabcd012354
PAIR 3221 71 41 CLOSED 6789efabcd012354
PAIR 3221 8 739 CLOSED 1203546789abdcef
PAIR 3311 3311 1145 CLOSED 0123456789bacdef
PAIR 3311 4211 1244 CLOSED 0123456789bacdef
PAIR 3311 5111 991 CLOSED 0123456789bacdef
PAIR 3311 332 507 CLOSED 012345cd6789baef
PAIR 3311 422 522 CLOSED 012345cd6789baef
PAIR 3311 431 522 CLOSED 012345cd6789baef
PAIR 3311 521 531 CLOSED 0123456789bacdef
PAIR 3311 611 517 CLOSED 012345cd6789baef
PAIR 3311 44 31 CLOSED 0123456789abcdef
PAIR 3311 53 43 CLOSED 0123456789bacdef
PAIR 3311 62 34 CLOSED 0123456789bacdef
PAIR 3311 71 31 CLOSED 0123546789bacdef
PAIR 3311 8 367 CLOSED 1203456789bacdef
PAIR 4211 4211 1044 CLOSED 89abcd01234567ef
PAIR 4211 5111 789 CLOSED 89abcd01234567ef
PAIR 4211 332 507 CLOSED 89abcd01234576ef
PAIR 4211 422 542 CLOSED 89abcd01234576ef
PAIR 4211 431 556 CLOSED 89abcd01234576ef
PAIR 4211 521 563 CLOSED 89abcd01234576ef
PAIR 4211 611 507 CLOSED 89abcd01234576ef
PAIR 4211 44 31 CLOSED 89abcd01234567ef
PAIR 4211 53 33 CLOSED 89abcd01234576ef
PAIR 4211 62 25 CLOSED 89abcd01234576ef
PAIR 4211 71 23 CLOSED 89abcd01234576ef
PAIR 4211 8 609 CLOSED 1203546789bacdef
PAIR 5111 5111 347 CLOSED abcdef0123456798
PAIR 5111 332 72 CLOSED abcdef0123456798
PAIR 5111 422 159 CLOSED abcdef0123456798
PAIR 5111 431 153 CLOSED abcdef0123456798
PAIR 5111 521 130 CLOSED abcdef0123456798
PAIR 5111 611 12 CLOSED abcdef0123456798
PAIR 5111 44 11 CLOSED abcdef0123456789
PAIR 5111 53 11 CLOSED abcdef0123456798
PAIR 5111 62 27 CLOSED abcdef0123456798
PAIR 5111 71 11 CLOSED abcdef0123456798
PAIR 5111 8 46 CLOSED abcdef0129738546
PAIR 332 332 93 CLOSED cdef0617234589ba
PAIR 332 422 109 CLOSED cdef0617234589ba
PAIR 332 431 2199 CLOSED cdef1302456789ba
PAIR 332 521 2717 CLOSED cdef1302456789ba
PAIR 332 611 37 CLOSED cdef0617234589ba
PAIR 332 44 13 CLOSED 012345cdef6789ab
PAIR 332 53 19 CLOSED cdef0167234589ab
PAIR 332 62 13 CLOSED cdef0167234589ab
PAIR 332 71 11 CLOSED cdef0167234589ba
PAIR 332 8 609 CLOSED cde0f612378549ba
PAIR 422 422 57 CLOSED 89abcdef01234567
PAIR 422 431 1695 CLOSED 89abcdef01234576
PAIR 422 521 2043 CLOSED 89abcdef01234576
PAIR 422 611 59 CLOSED 89abcdef01234576
PAIR 422 44 11 CLOSED 89abcdef01234567
PAIR 422 53 19 CLOSED 89abcdef01234567
PAIR 422 62 13 CLOSED 89abcdef01234567
PAIR 422 71 11 CLOSED 89abcdef01234567
PAIR 422 8 1297 CLOSED 89bca07dfe152364
PAIR 431 431 1205 CLOSED ef89abcd01234576
PAIR 431 521 865 CLOSED ef89abcd01234576
PAIR 431 611 241 CLOSED ef89abcd01234576
PAIR 431 44 13 CLOSED 89abcd01234567ef
PAIR 431 53 35 CLOSED 89abcd01234576ef
PAIR 431 62 35 CLOSED 89abcd01234576ef
PAIR 431 71 23 CLOSED 89abcd01234576ef
PAIR 431 8 138 CLOSED ef89a012bdc34576
PAIR 521 521 805 CLOSED efabcd0123456798
PAIR 521 611 263 CLOSED abcdef0123456798
PAIR 521 44 11 CLOSED abcdef0123456789
PAIR 521 53 23 CLOSED abcdef0123456789
PAIR 521 62 17 CLOSED abcdef0123456798
PAIR 521 71 15 CLOSED abcdef0123456798
PAIR 521 8 254 CLOSED efabcd0912783546
PAIR 611 611 12 CLOSED cdef0123456789ab
PAIR 611 44 11 CLOSED 0123456789abcdef
PAIR 611 53 11 CLOSED 0123456789abcdef
PAIR 611 62 13 CLOSED 0123456789abcdef
PAIR 611 71 11 CLOSED 0123456789abcdef
PAIR 611 8 46 CLOSED cdef012b9a374586
PAIR 44 44 11 CLOSED 1354206897bacdef
PAIR 44 53 11 CLOSED 0123456789abcdef
PAIR 44 62 13 CLOSED 0132456789bacdef
PAIR 44 71 11 CLOSED 0123456789bacdef
PAIR 44 8 46 CLOSED 01892a345bc76dfe
PAIR 53 53 11 CLOSED abcdef0123456789
PAIR 53 62 13 CLOSED abcdef0123456789
PAIR 53 71 11 CLOSED abcdef0123456798
PAIR 53 8 14 CLOSED abc012978dfe3546
PAIR 62 62 13 CLOSED cdef0123456789ab
PAIR 62 71 11 CLOSED cdef0123456789ab
PAIR 62 8 14 CLOSED cdef012b9a374568
PAIR 71 71 11 CLOSED 0123456789abcdef
PAIR 71 8 46 CLOSED 01bd2cef349a5768
PAIR 8 8 37882 CLOSED 12bc056dfe9a3478
"""


def test_certificate(cache=None,pair=None):
    from array import array
    data=CERT.encode("ascii")
    require(hashlib.sha256(data).hexdigest()=="142d47d572b66f21a92dc26cde46043e811f41a488fd7b36516cc6a66366f4e0","canonical transcript")
    rows=[s.split() for s in CERT.splitlines()]
    libs={x[1]:x[2:] for x in rows if x[0]=="LIB"}
    pairs=[x for x in rows if x[0]=="PAIR"]
    shapes=[]
    for k in range(1,9):
        for parts in it.combinations_with_replacement(range(1,9),k):
            if sum(parts)==8:
                shapes.append("".join(str(z) for z in reversed(parts)))
    needed={tuple(sorted((s,t))) for s,t in it.combinations_with_replacement(shapes,2) if sum(core_hist(16,8-len(s),8-len(t))[3:])}
    got={tuple(sorted((x[1],x[2]))) for x in pairs}
    require(len(libs)==18 and len(shapes)==22 and len(needed)==123 and len(pairs)==123 and needed==got,"full exact bad-type inventory")
    require(all(x[4]=="CLOSED" and set(x[5])==set("0123456789abcdef") for x in pairs),"complete orders")
    require(sum(int(x[3]) for x in pairs)==247423,"final number of search nodes")
    if not cache:
        return
    pairset={tuple(sorted(p.split(":"))) for p in pair} if pair else got
    require(pairset<=got,"unknown replay pair")
    @lru_cache(2)
    def test_load(s):
        file=Path(cache).joinpath("hajos_16c-v2b250000-16-120000-"+s+".bin")
        with file.open("rb") as f:
            header=f.readline().decode("ascii").split()
            data=f.read()
        require(header==libs[s] and hashlib.sha256(data).hexdigest()==header[1],"profile bytes "+s)
        t=array("i")
        t.frombytes(data)
        if sys.byteorder!="little":
            t.byteswap()
        return t
    for _,s,t,ns,_,o in pairs:
        if tuple(sorted((s,t))) not in pairset:
            continue
        tw=[]
        for part in [s,t]:
            pp=core_ports(tuple(map(int,part)))
            tw.append([(i-1,i) for i in range(1,16) if pp[i-1]==pp[i]])
        out=core_replay(16,test_load(s),test_load(t),tuple(int(c,16) for c in o),tw[0],tw[1])
        require(out==(int(ns),0),"independent branch replay "+s+":"+t)
        print("REPLAY",s,t,out[0],out[1],flush=True)


def main():
    sys.stdout.reconfigure(encoding="utf-8",newline="\n")
    sys.stderr.reconfigure(encoding="utf-8",newline="\n")
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--replay",help="independently rebuild the whole search from the 18 checked trainer profile caches")
    parser.add_argument("--pairs",nargs="+",help="optional s:t filter for --replay")
    opt=parser.parse_args()
    src=Path(__file__).read_bytes().decode("utf-8")
    test_format(src)
    test_species_direct()
    test_smoke()
    test_rails()
    test_mutate(src)
    test_certificate(opt.replay,opt.pairs)
    rows=[core_hist(16,p,q) for p in range(8) for q in range(p,8)]
    require(all(sum(row)==math.factorial(16) for row in rows),"16! conservation")
    require(test_digest(rows)=="37508c94a5f969361ee77a71cb25e3c75a54748934cdd3df95c35e4c6b2ff766","full labelled census")
    print("16-port monochrome census:",test_digest(rows))
    print("Independent d=1,2,3 libraries/profiles: 31,22; K9/K9 and K19/K23 worst-interface physical covers: PASS")
    print("Hinge: 672 genuinely mixed six-label permutations; two physical covers. Wiring: 6 vs 7/7.")
    print("Production functions / dedicated-error semantic mutants:",len(CASES),sum(map(len,CASES.values())))


if __name__=="__main__":
    main()
