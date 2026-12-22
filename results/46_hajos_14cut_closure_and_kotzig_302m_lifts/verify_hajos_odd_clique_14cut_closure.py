"""Hajos stage. Rebuild finite all-order certificates. Python 3.9 stdlib."""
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


TYPES = ('7', '61', '52', '43', '511', '421', '331', '322', '4111', '3211', '2221')
LIMIT = 20000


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
    if limit >= fac:
        yield from it.permutations(range(v))
        return
    for z in range(limit):
        r = (3803*z) % fac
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


def core_profiles(uni, lib, n):
    es = list(it.combinations(range(n),2))
    ranks = {e:i for i,e in enumerate(es)}
    levels = [Counter() for _ in range(n//2+1)]
    total = Counter()
    for s, c in zip(uni, lib):
        if c < 1:
            continue
        row = tuple(ranks[e] for e in s)
        total[c] += 1
        levels[c].update(row)
        levels[c].update(it.combinations(row,2))
    tails = {}
    for key in it.chain(range(len(es)),it.combinations(range(len(es)),2)):
        tails[key] = tuple(sum(levels[j][key] for j in range(i,len(levels))) for i in range(len(levels)))
    return tails, tuple(total[k] for k in range(n//2+1))


def core_bad(x,y,h,size):
    return all(x[i]+y[h-i] <= size for i in range(1,h))


def core_search(n, L, R, lt, rt):
    h = n//2
    es = list(it.combinations(range(n),2))
    ei = {e:i for i,e in enumerate(es)}
    ei.update({(b,a):i for i,(a,b) in enumerate(es)})
    size1 = math.prod(range(1,n-2,2))
    size2 = math.prod(range(1,n-4,2))
    allowed = [[core_bad(L[a],R[b],h,size1) for b in range(len(es))] for a in range(len(es))]
    order = list(range(n))
    for i in range(n):
        k = max(range(i,n), key=lambda j:sum(allowed[ei[order[j],order[a]]].count(False) for a in range(i)))
        order[i],order[k] = order[k],order[i]
    f = [-1]*n
    nodes = [0]*(n+1)
    pred = {}
    for a,b in lt:
        if order.index(b)<order.index(a):
            a,b = b,a
        pred[b] = a
    mate = {b:a for a,b in rt}
    memo = {}
    def visit(hh, used):
        nodes[hh] += 1
        if hh == n:
            return
        x = order[hh]
        for y in range(n):
            if used >> y & 1 or (x in pred and f[pred[x]] > y) or (y in mate and not used >> mate[y] & 1):
                continue
            edges = [(a,ei[x,a],ei[y,f[a]]) for a in order[:hh]]
            if any(not allowed[a][b] for _,a,b in edges):
                continue
            valid = True
            for p,a,b in edges:
                for c,d in it.combinations((u for u in order[:hh] if u!=p),2):
                    c1 = ei[c,d]
                    c2 = ei[f[c],f[d]]
                    lx = L[(min(a,c1),max(a,c1))]
                    ry = R[(min(b,c2),max(b,c2))]
                    key = (lx,ry)
                    flag = memo.get(key)
                    if flag is None:
                        flag = core_bad(lx,ry,h,size2)
                        memo[key] = flag
                    if not flag:
                        valid = False
                        break
                if not valid:
                    break
            if valid:
                f[x] = y
                visit(hh+1, used | (1<<y))
                f[x] = -1
    visit(0,0)
    return nodes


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


def core_fold(s):
    n = 2*s
    return tuple(sorted((i,n-1-i) for i in range(s)))


def core_block_bound(deg):
    if max(deg) <= 2:
        return 1
    beta = sum(deg)//2-len(deg)+1
    loss = 1+(sum(max(0,x//2-2) for x in deg)+1)//2
    return beta-loss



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




def core_realize(m, groups, pairing, forbidden=(), start=0):
    gone = set(forbidden)
    el, labs = [], []
    tab = core_dir(m)
    for j, group in enumerate(groups):
        chosen = []
        for a,b in tab:
            if tab[a,b][0]==start+j and tab[a,b][2]==0 and a not in gone and b not in gone:
                chosen.append((a,b))
                gone.update((a,b))
                if len(chosen)==len(group):
                    break
        require(len(chosen)==len(group),'failed physical-edge selection')
        ends = [u for e in chosen for u in e]
        want = {(a,pairing[a]) for e in group for a in e}
        for flips in it.product((0,1),repeat=len(group)):
            labels = [u for e,k in zip(group,flips) for u in (e[::-1] if k else e)]
            seg,_ = core_paths(m,ends,labels)
            if set(seg)==want:
                el.extend(ends)
                labs.extend(labels)
                break
        else:
            raise CheckError('segment reflection failed')
    return el,labs


def core_solve(parts=TYPES,lim=LIMIT,n=14):
    h=n//2
    uni = list(core_match(tuple(range(n))))
    ids = {s:i for i,s in enumerate(uni)}
    profiles, tabs, digests, twins = {}, {}, {}, {}
    for part in parts:
        partspec = tuple(map(int,part))
        lib = core_window(partspec,uni,ids,lim)
        digests[part] = hashlib.sha256(lib).hexdigest()
        profiles[part],hist = core_profiles(uni,lib,n)
        tabs[part] = [sum(hist[j:]) for j in range(2,6)]
        pp = core_ports(partspec)
        twins[part] = [(i-1,i) for i in range(1,n) if pp[i-1]==pp[i]]
    checks = {}
    for i,a in enumerate(parts):
        for b in parts[i:]:
            p,q = h-len(a),h-len(b)
            if min(p,q)<4 and p+q<h+2:
                continue
            nodes = core_search(n,profiles[a],profiles[b],twins[a],twins[b])
            require(nodes[-1]==0,'surviving port bijection '+a+'/'+b)
            checks[a+'/'+b] = sum(nodes)
    return tabs,digests,checks



# === END PRODUCTION CORE ===
def require(flag,msg):
    if not flag:
        raise CheckError(msg)

def test_witnesses():
    identity=list(range(14))
    f=[0,4,1,2,3,8,5,6,7,12,9,10,11,13]
    path=core_ports((7,))
    for m,r,a,labs,ra,num in [
        (4,4,[0,5,7,2,4,1,3,6],[0,1,2,3,4,6,5,7,8,9,10,11,12,13],identity,8),
        (9,11,[6,2,7,5,1,4,0,3],[0,2,1,3,4,6,5,7,8,10,9,11,12,13],[0,1,2,4,3,5,6,7,8,9,10,11,12,13],15)]:
        el,er=[a[i] for i in path],path
        cs=core_glue(m,r,el,er,labs,ra,f)
        require(len(cs)==num and core_verify(cs,test_target(m,r,el,er,labs,ra,f),m+r),'P8 physical graph')
    for sizes,m,r in [([1,2],6,7),([1,2,3],12,14)]:
        n=2*sum(sizes)
        f=list(range(n))
        phi={}
        groups=[[],[]]
        off=0
        for s in sizes:
            for x,y in core_fold(s):
                phi[x+off],phi[y+off]=y+off,x+off
            for side in (0,1):
                remaining={tuple(sorted((off+(2*j+side)%(2*s),off+(2*j+side+1)%(2*s)))) for j in range(s)}
                while remaining:
                    e=min(remaining)
                    orbit={e,tuple(sorted(phi[k] for k in e))}
                    require(orbit<=remaining,'reflection')
                    groups[side].append(sorted(orbit))
                    remaining-=orbit
            off+=2*s
        el,la=core_realize(m,groups[0],phi)
        er,ra=core_realize(r,groups[1],phi)
        cs=core_glue(m,r,el,er,la,ra,f)
        target=test_target(m,r,el,er,la,ra,f)
        expect=m+r-len(sizes)
        require(len(cs)==expect and core_verify(cs,target,expect),'asynchronous physical graph')
    for h in range(2,9):
        deg=[2*h,2*h]+[2]*(2*h)
        cs=[(0,j,1,j+1) for j in range(2,2*h+2,2)]
        target={(u,v) for u in range(2) for v in range(2,2*h+2)}
        require(core_block_bound(deg)==h and core_verify(cs,target,h),'shared hubs')
        tr=[(0,2*k+1,2*k+2) for k in range(h)]
        target={(a,b) for a,b in it.chain.from_iterable(it.combinations(sorted(c),2) for c in tr)}
        require(core_verify(tr,target,h) and sum(core_block_bound([2,2,2]) for c in tr)==h,'cactus')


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
    if name=='profiles':
        v,h=z['core_profiles'](uni,list(range(4))*3+[1,1,2],6)
        return [list(v.values()),h]
    if name=='bad':
        return [z['core_bad'](a,b,4,2) for a in it.product(range(3),repeat=5) for b in ((0,2,0,1,2),(0,0,2,0,0))]
    if name in ('search','visit'):
        prof,_=core_profiles(uni,[0]*15,6)
        u,_=core_profiles(uni,[3]*15,6)
        k,v=next(iter(prof.items()))
        prof[k]=(0,3,3,3)
        return [z['core_search'](6,x,y,[(0,1)],[(2,3)]) for x,y in [(prof,prof),(prof,u),(u,u)]]
    if name=='species':
        return [sorted(z['core_species'](8,p,q).items()) for p in range(5) for q in range(5)]
    if name=='hist':
        return [z['core_hist'](8,p,q) for p in range(1,4) for q in range(1,4)]
    if name=='fold':
        return [z['core_fold'](s) for s in range(1,8)]
    if name=='block_bound':
        return [z['core_block_bound'](x) for x in ([2]*4,[6,6,2,2],[4,4,4,4],[6,4,4,4,2])]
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
    if name=='realize':
        return z['core_realize'](5,[[(0,1)],[(2,3),(4,5)]],{0:1,1:0,2:4,4:2,3:5,5:3})
    if name=='solve':
        return z['core_solve'](('2','11'),5,4)
    raise CheckError('unknown fixture '+name)

CASES = {
    'match': [('for i in range(1, len(v)):','for i in range(2, len(v)):'),('((v[0], v[i]),)+r','((v[i], v[0]),)+r')],
    'ports': [('off += length+1','off += length'),('a.extend((off+j, off+j+1))','a.extend((off+j+1, off+j))')],
    'generators': [('if a[j] == a[j-1]:','if a[j] != a[j-1]:'),('if i and len(s) == len(segments[i-1]):','if i and len(s) < len(segments[i-1]):')],
    'dir': [('seq.append((c-m) % n)','seq.append((c-m+1) % n)'),('tab[b, a] = (c, j, 1)','tab[b, a] = (c, j, 0)')],
    'sample': [('(3803*z) % fac','(3804*z) % fac'),('seq.append(pool.pop(i))','seq.append(pool.pop(-i-1))')],
    'sig': [('a = vals[j-1][2]','a = vals[j-1][1]'),('tuple(sorted(sig)), len(group)','tuple(sorted(sig)), len(ports)//2')],
    'orbits': [('for pg in maps:','for pg in maps[:1]:'),('todo.append(k)','todo.extend(())')],
    'window': [('for emb in pool:','for emb in pool[:1]:'),('bytearray(map(min, common,','bytearray(map(max, common,')],
    'profiles': [('levels[c].update(row)','levels[c].update(row[1:])'),('it.combinations(row,2)','it.combinations(row[1:],2)')],
    'bad': [(' <= size for i',' < size for i'),('y[h-i] <=','y[i] <=')],
    'search': [('size1 = math.prod(range(1,n-2,2))','size1 = math.prod(range(1,n,2))'),('pred[b] = a','pred[a] = b')],
    'visit': [('f[pred[x]] > y','f[pred[x]] < y'),('if any(not allowed[a][b]','if any(allowed[a][b]')],
    'species': [('ff//s))','ff//(s+1)))'),('max(m,mm)] +=','min(m,mm)] +=')],
    'hist': [('res[z+2-m] +=','res[z+1-m] +='),('fac(n)-sum(res)','sum(res)')],
    'fold': [('(i,n-1-i) for','(i,n-2-i) for'),('for i in range(s)))','for i in range(s-1)))')],
    'block_bound': [('return beta-loss','return beta'),('x//2-2) for x','x//2-1) for x')],
    'paths': [('closed.append(tuple(a for _,a,_ in arcs))','closed.append(tuple(b for _,_,b in arcs))'),('route.append(arcs[k][2])','route.append(arcs[k][1])')],
    'glue': [('off = 2*m+1','off = 2*m'),('path+tuple(x+off for x in other)','path+tuple(x+off for x in reversed(other))')],
    'verify': [('len(cycles)>cap','len(cycles)>=cap'),('and set(flat)==target','or set(flat)==target')],
    'realize': [('start+j and tab','start+j+1 and tab'),('for a,b in tab:','for a,b in reversed(list(tab)):')],
    'solve': [('core_window(partspec,uni,ids,lim)','core_window(partspec,uni,ids,1)'),('sum(hist[j:]) for j','sum(hist[j+1:]) for j')]
}


def test_digest(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode('ascii')).hexdigest()


def test_mutate(source):
    core=source.split('# === END PRODUCTION CORE ===')[0]
    ft=ast.parse(core)
    defnames={e.name for e in ast.walk(ft) if isinstance(e,ast.FunctionDef)}
    allf={e.name for e in ast.walk(ast.parse(source)) if isinstance(e,ast.FunctionDef)}
    require(allf-defnames=={k for k in allf if k.startswith('test_')}|{'main','require'},'undeclared production section')
    require(defnames=={'core_'+k if k!='visit' else k for k in CASES},'all production functions named')
    for key,cases in CASES.items():
        owner='core_'+key if key!='visit' else key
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

TEST_HASH = {
    'match':'6b5dd69e111735e76a0c62deebd6439ab1fc457b8ecc22193b7b7b927a766c15',
    'ports':'bb7814f06765d3f7b1ba34805c55fe66902435503895f33f3c070b89c3454b6e',
    'generators':'b7290a65556dc4ea76d301f4898681527108eab48cc9ae955ac94e5c7b15fae2',
    'dir':'49cf2f7a4ede9efb1972a4e2e7bd0cc7467750c8ea7bf213fa4b6d72fd1ff278',
    'sample':'b726177e8d1650df1b63a7c781a3069a1f42971d46c083b354a34776ed8ad7be',
    'sig':'c8c2899b2cbc53c4daf205f8780a0cc01ef2b8cb4338aa7b82c1acc176deb93e',
    'orbits':'dc42bc332a1a10cc64e95a00a22de25d33aa2b3487bbecf91350b43b1b2b0e33',
    'window':'e930c828ce892fcad827d679804e1dce087a5161bc5e89c44bce1fc49758c1b9',
    'profiles':'69c5a0defa3edc4b6dcef62f427662f85f14b3d037ae36a6497b093567f449c3',
    'bad':'027e05c65ad81c88b4e2233418a533e3b6b07a7ff0ee07947821d4dabf15e0e6',
    'search':'bd98da8e50eca928e658f33417a8f1b9a095bc446e1db03606f02fb505a19582',
    'visit':'bd98da8e50eca928e658f33417a8f1b9a095bc446e1db03606f02fb505a19582',
    'species':'bfd542c759ed44f0b66134ba519eee19a48e78ee729a4a3e5e5e6ccb352aec9a',
    'hist':'b84a02b017d1b7ff4a67a7d0dcaf03315e6723a636ba0675c3e09eb2e93cc46b',
    'fold':'dae95e6ca871c58b6b9c47b0796e02f30c866b6f5fd0df3ba988d0208012b7f7',
    'block_bound':'fd0c840a3972d6c1bac192a75d8ebc833d33d9f09d25110acc418e787edb8204',
    'paths':'84a1c67b24bf5e86d0ea20a16e9b653fb8c5f0fd493a7dc313f98309d9afde83',
    'glue':'d5f58b4f84402ada1acc255ef55ad5d0fc1b12c9b15057e411b784b94caf2f65',
    'verify':'df67e93a0fafad9a1fcff61114c15cfaff9e54579706a2aaee73cd0f8f85faac',
    'realize':'afd4e0710d25cf1287cc4ff9591b27ef31e661c6c4743239dde7828adcb59a69',
    'solve':'d646f3ff769c8a007ebc151c48695ac9c27cc47c6bc439a07ca2257e30c9cf07',
}
FULL_HASH='2d4f8a0e31cb32f283dc671c3accd6ea4a678042976d619bdfe04587ebb10c89'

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


def main():
    sys.stdout.reconfigure(encoding='utf-8',newline='\n')
    sys.stderr.reconfigure(encoding='utf-8',newline='\n')
    src=Path(__file__).read_bytes().decode('utf-8')
    test_format(src)
    test_species_direct()
    test_witnesses()
    test_mutate(src)
    eq=core_solve()
    require(test_digest(eq)==FULL_HASH,'full library and all 39 bijection searches')
    print("hajos_14c | h=7 all fitting odd clique orders | 11 full libraries | 39 gates | 95125 nodes | 0 survivors")
    rows=[core_hist(14,p,q) for p,q in ((3,6),(4,4),(4,5),(4,6),(5,5),(5,6),(6,6))]
    require(test_digest(rows)=='c1481c84166f3a34b437da35024a08619707c83d6675e42ff3ddb349931ad59e','labelled census')
    print("7 labelled census rows:",test_digest(rows))
    print("Source mutants:",sum(map(len,CASES.values())),"| physical P8, asynchronous, block and cactus checks: PASS")
    print("Full table:",FULL_HASH)


if __name__=='__main__':
    main()
