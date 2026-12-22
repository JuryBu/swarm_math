import itertools as it
import sys
from collections import Counter
from functools import lru_cache
import hashlib
from pathlib import Path
import ast

def check(ok, tag):
    if not ok:
        raise ValueError(tag)

def bits(m):
    return bin(m).count("1")

def canon(row):
    return tuple(sorted(row))

def universes():
    odd = tuple(i for i in range(1, 32) if bits(i) % 2 == 1)
    fr = {r for r in it.combinations_with_replacement(odd, 3) if not (r[0] & r[1] & r[2])}
    tri = [m for m in odd if bits(m) == 3]
    units = [1 << i for i in range(5)]
    bf = {canon(units + [31])}
    for a, b in it.combinations_with_replacement(tri, 2):
        singles = [x for x in units for _ in range(2 - bool(x & a) - bool(x & b))]
        bf.add(canon(singles + [a, b]))
    return bf, fr

def matchings(n, edges, ports):
    adj = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        adj[u].append((v, i))
        adj[v].append((u, i))
    for i, u in enumerate(ports):
        adj[u].append((-1, i))
    tab = {}
    def go(rem, port, inner):
        if not rem:
            tab.setdefault(port, []).append(inner)
            return
        v = (rem & -rem).bit_length() - 1
        rest = rem ^ (1 << v)
        for w, i in adj[v]:
            if w < 0:
                go(rest, port | (1 << i), inner)
            elif rest & (1 << w):
                go(rest ^ (1 << w), port, inner | (1 << i))
    go((1 << n) - 1, 0, 0)
    return tab

def spectra(g):
    n, ed, ports = g
    tab = matchings(n, ed, ports)
    full = (1 << len(ed)) - 1
    bset, fset = set(), set()
    for row in UB:
        if all(m in tab for m in row):
            lists = sorted((tab[m] for m in row), key=len)
            def covers(i, one, two):
                if i == 6:
                    return two == full
                for h in lists[i]:
                    if not (h & two) and covers(i + 1, one | h, two | (one & h)):
                        return True
                return False
            if covers(0, 0, 0):
                bset.add(row)
    for row in UF:
        if all(m in tab for m in row):
            if any(not (a & b & c) for a, b, c in it.product(*(tab[m] for m in row))):
                fset.add(row)
    return bset, fset

def build(core, loads):
    n = max(max(e) for e in core) + 1
    ed, ports = [], []
    for (a, b), k in zip(core, loads):
        for _ in range(k):
            ed.append((a, n))
            ports.append(n)
            a, n = n, n + 1
        ed.append((a, b))
    return n, tuple(ed), tuple(ports)

def weakcomp(n, k):
    if k == 1:
        yield (n,)
    else:
        for i in range(n + 1):
            for tail in weakcomp(n - i, k - 1):
                yield (i,) + tail

def pole_ok(g):
    n, ed, ports = g
    # Connected cyclic sets must have boundary >= 5. Any violating cyclic
    # connected set has a violating 2-core: removing a leaf drops the boundary by 1.
    # An equivalent kernel-subset test is given below (expanded induced sets).
    for mask in range(1, 1 << n):
        nset = bits(mask)
        inside = sum(bool(mask & (1 << a)) and bool(mask & (1 << b)) for a, b in ed)
        if inside >= nset and 3 * nset - 2 * inside < 5:
            return False
    return True

def maps(core):
    k = max(max(x) for x in core) + 1
    if k == 2:
        return tuple(it.permutations(range(3)))
    ed = {tuple(sorted(e)):i for i, e in enumerate(core)}
    ans = []
    for p in it.permutations(range(k)):
        ee = [tuple(sorted((p[a], p[b]))) for a, b in core]
        if all(e in ed for e in ee):
            ans.append(tuple(ed[e] for e in ee))
    return ans

def loads_for(core):
    autos = maps(core)
    for w in weakcomp(5, len(core)):
        if all(tuple(w[i] for i in p) >= w for p in autos):
            yield w

def cap_specs(g):
    out = []
    for p in it.permutations(range(5)):
        h = (g[0], g[1], tuple(g[2][i] for i in p))
        s, f = spectra(h)
        z = (frozenset(s), frozenset(f))
        if z not in out:
            out.append(z)
    return out

UB, UF = universes()
C5 = (5, [(i, (i+1)%5) for i in range(5)], range(5))
P3 = (3, [(0, 1), (1, 2)], [0, 0, 1, 2, 2])
THETA = ((0,1),)*3
K4 = tuple(it.combinations(range(4),2))
K33 = tuple(it.product(range(3),range(3,6)))
PRISM = ((0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5))

def factors(n, least=3):
    if n == 0:
        yield ()
    for a in range(least, n+1):
        for q in factors(n-a, a):
            yield (a,) + q

def complements(left, blocked):
    if not left:
        yield ()
    else:
        a = left[0]
        for j, b in enumerate(left[1:], 1):
            if (a, b) not in blocked:
                for q in complements(left[1:j] + left[j+1:], blocked):
                    yield ((a, b),) + q

def adjacency(co):
    adj = [set() for _ in range(max(max(x) for x in co)+1)]
    for a, b in co:
        adj[a].add(b)
        adj[b].add(a)
    return adj

def isomaps(ag, bg):
    n = len(ag)
    seq = [0]
    while len(seq) < n:
        seq.append(max(set(range(n))-set(seq), key=lambda x:len(set(seq) & ag[x])))
    def rec(pre, rest):
        if not rest:
            yield dict(zip(seq, pre))
            return
        x = seq[len(pre)]
        for y in rest:
            if all((z in ag[x]) == (w in bg[y]) for z,w in zip(seq,pre)):
                yield from rec(pre+[y], rest-{y})
    yield from rec([], set(range(n)))

def core_list(n):
    graphs = []
    adjs = []
    for lens in factors(n):
        cycle = set()
        start = 0
        for l in lens:
            for j in range(l):
                cycle.add(tuple(sorted((start+j,start+(j+1)%l))))
            start += l
        for mat in complements(tuple(range(n)), cycle):
            e = tuple(sorted(cycle.union(mat)))
            ag = adjacency(e)
            if any(next(isomaps(ag,bg),None) is not None for bg in adjs):
                continue
            # A connected cubic core with a cut of size <=2 cannot occur.
            if any(sum(((m >> a) ^ (m >> b)) & 1 for a,b in e)<3 for m in range(1,1 << (n-1))):
                continue
            graphs.append(e)
            adjs.append(ag)
    return graphs

def orbit_maps(co):
    if co == THETA:
        return tuple(it.permutations(range(3)))
    ag = adjacency(co)
    ed = {tuple(sorted(e)):i for i,e in enumerate(co)}
    return [tuple(ed[tuple(sorted((p[a],p[b])))] for a,b in co) for p in isomaps(ag,ag)]

def tests(co):
    checks = []
    for mask in range(1,1 << len(co)):
        cut = [i for i in range(len(co)) if mask & (1<<i)]
        counts = Counter(x for i in cut for x in co[i])
        if min(counts.values()) >= 2:
            demand = 5 - 3*len(counts) + 2*len(cut)
            if demand > 0:
                checks.append((tuple(cut),demand))
    return checks

def good_loads(co):
    action, clauses = orbit_maps(co), tests(co)
    seen = set()
    for row in weakcomp(5,len(co)):
        if row in seen:
            continue
        seen.update(tuple(row[i] for i in p) for p in action)
        if all(sum(row[i] for i in cut) >= d for cut,d in clauses):
            yield row

def wires():
    for i,j in it.combinations(range(5),2):
        wire = (1<<i) | (1<<j)
        def ok(m):
            return (m & wire) in (0,wire) and bits(m & (31 ^ wire)) == 1
        yield ({r for r in UB if all(map(ok,r))},{r for r in UF if all(map(ok,r))})

GRAPHS = {
 'B1/19669':'Qs??GODB?E@OOGG@G@@?_C?cO@_',
 'B2/2760':'Qs?G?KCA_@@?CgCQC?a?GGCD?G_',
 'L1/1215':'Us????@?_P?aA_@O@G?K?OK?OH@?K?_?__?_O??W',
 'L2/1217':"Us???CG@?O?"+chr(96)+"?c?W@G?K?OK?OH@?K?_?__?_O??W",
 'Sz/1338':('qs?GO?G?W??O?H@??_?C???c?H??g???_??_??OG?@????@???@????_???G??A@??A_????AO??H?????H???@@????E???O????@????????'
            'A@????@A?????Q?????B??????A??????CGA??????A??????O?????PG?????Ga?????AGG?????P?G??????OC??????__'),
 'CS1/968':"Ys??G?K?_A_GA?@?"+chr(96)+"O?A???C?GG@_??G?O?PG?W?_GOG??oG??OO?_?_",
 'CS2/970':"Ys?GO?@A??_H?g@??AG?E@A?B???G?@?CO?SO?A"+chr(96)+"??AC?C?C??@O??A_",
 'G5/1106':('gs????????_A???O_G??A??g????O??Gc?CC?AAGC_??S??@O?A@_??@????OC????K????CC?@?G??@?C??C???_A????A????Cc???ACC???@OG???I?A????AA???A?@'),
}

def decode(s):
    n = ord(s[0])-63
    seq = ''.join(format(ord(c)-63,'06b') for c in s[1:])
    pairs = [(i,j) for j in range(n) for i in range(j)]
    check(0 <= len(seq)-len(pairs) < 6 and '1' not in seq[len(pairs):], 'graph6 length')
    return tuple(p for p, bit in zip(pairs,seq) if bit == '1')

def named_graphs():
    out = {k:decode(s) for k,s in GRAPHS.items()}
    out['P10'] = tuple([(i,(i+1)%5) for i in range(5)]+[(5+i,5+(i+2)%5) for i in range(5)]+[(i,i+5) for i in range(5)])
    for k in (5,7):
        edges = [(i,j*k+i) for i in range(k) for j in (1,2,3)]
        for j in (1,2,3):
            for i in range(k-1):
                edges.append((j*k+i,j*k+i+1))
        edges += [(2*k-1,k),(3*k-1,3*k),(4*k-1,2*k)]
        out['J'+str(k)] = tuple(edges)
    return out

def reach(adj, S):
    a, seen = S & -S, 0
    while a:
        x = a & -a
        i = x.bit_length()-1
        seen |= x
        a = (a | (adj[i] & S)) & ~seen
    return seen

def bonds5(ed):
    n = max(max(e) for e in ed)+1
    adj = [0]*n
    star = [0]*n
    for j,(u,v) in enumerate(ed):
        adj[u] |= 1<<v
        adj[v] |= 1<<u
        star[u] |= 1<<j
        star[v] |= 1<<j
    check(all(bits(a)==3 for a in adj), 'cubic input')
    order, parent = [0], {0:-1}
    for u in order:
        for v in range(n):
            if (adj[u] >> v) & 1 and v not in parent:
                order.append(v)
                parent[v] = u
    check(len(order)==n,'connected input')
    shore = [1<<i for i in range(n)]
    for v in reversed(order[1:]):
        shore[parent[v]] ^= shore[v]
        star[parent[v]] ^= star[v]
    allv = (1<<n)-1
    def go(lo, left, cross, S):
        if not left:
            if bits(cross)==5 and min(bits(S),n-bits(S))>=5:
                if reach(adj,S)==S and reach(adj,allv^S)==allv^S:
                    yield min((S, allv^S),key=lambda m:(bits(m),m))
            return
        for v in range(lo,n-left+1):
            yield from go(v+1,left-1,cross^star[v],S^shore[v])
    for k in range(1,6):
        yield from go(1,k,0,0)

def fragment(ed,mask):
    chosen = [a for a in range(mask.bit_length()) if mask & (1<<a)]
    idx = {v:i for i,v in enumerate(chosen)}
    inside, ports = [], []
    for a,b in ed:
        if a in idx and b in idx:
            inside.append((idx[a],idx[b]))
        elif a in idx:
            ports.append(idx[a])
        elif b in idx:
            ports.append(idx[b])
    return len(chosen),inside,ports

def named_tables(only=None):
    out = {}
    for nm,ed in named_graphs().items():
        if only is not None and nm != only:
            continue
        rows = []
        for s in bonds5(ed):
            h = fragment(ed,s)
            if h[0] <= 15:
                b,f = spectra(h)
                rows.append((h[0],len(b),len(f)))
            else:
                rows.append((h[0],0,0))
        out[nm] = sorted(Counter(rows).items())
    return out

def dual_spectra(g):
    # Independent local matcher: specify the ports FIRST, tile the rest by internal edges.
    n, ed, ports = g
    e = len(ed)
    ims = []
    for s in range(32):
        terminal = [u for i,u in enumerate(ports) if s & (1<<i)]
        if len(set(terminal)) != len(terminal):
            continue
        rem = set(range(n))-set(terminal)
        def tile(R, m):
            if not R:
                ims.append((s,m | (s<<e)))
            else:
                a = min(R)
                for j,(u,v) in enumerate(ed):
                    if a in (u,v) and u in R and v in R:
                        tile(R-{u,v},m | (1<<j))
        tile(rem,0)
    full = (1 << (e+5))-1
    types = {}
    fr = set()
    for (s,a),(t,b),(u,c) in it.combinations_with_replacement(ims,3):
        if a & b & c:
            continue
        row = canon((s,t,u))
        fr.add(row)
        types.setdefault((a|b|c,(a&b)|(a&c)|(b&c)),set()).add(row)
    bf = set()
    for (one,two),left in types.items():
        right = types.get((full^two,full^one),())
        for a in left:
            for b in right:
                bf.add(canon(a+b))
    return bf, fr

def wire_mask(b, f):
    qb, qf = 0, 0
    for i,(u,v) in enumerate(WIRES):
        if u <= b:
            qb |= 1<<i
        if v <= f:
            qf |= 1<<i
    return qb,qf

WIRES = tuple(wires())
KITE = (5,[(1,3),(1,4),(2,3),(2,4),(3,4)],[0,0,0,1,2])


def robust(mask):
    p=[set(pair) for j,pair in enumerate(it.combinations(range(5),2)) if mask & (1<<j)]
    return len(p)>=3 or (len(p)==2 and bool(p[0] & p[1]))

def test_robust():
    check(not robust(0) and not robust(1) and not robust(192),'disjoint cherries')
    check(robust((1<<6)|(1<<9)) and robust((1<<4)|(1<<8)) and robust(7),'overlap or three cherries')
    cap=(9,[(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(5,7),(5,8),(6,7),(6,8),(7,8)],[2,3,4,5,6])
    check(spectra(cap)==WIRES[9],'separate five distinct terminals')
    return True


def expanded_path():
    edge=[]
    for a in (0,5):
        edge.extend((a+i,a+j) for i in (0,1) for j in (2,3,4))
    edge.extend(((4,10),(9,10)))
    return 11,edge,[2,3,10,7,8]

def relabel(S,p):
    lookup={m:sum(1<<p[i] for i in range(5) if m & (1<<i)) for m in range(32)}
    return {canon(lookup[m] for m in r) for r in S}

REPAIR = {
 (11,0,'001020200'):('theta',(0,1,4,3,2)),
 (13,1,'000001011011'):('C5',(0,3,1,2,4)),
 (15,0,'010100101000100'):('C5',(0,3,1,2,4)),
 (15,2,'110000001000110'):('path',(0,1,2,3,4)),
 (15,4,'011100010000010'):('theta',(0,1,3,4,2)),
 (15,9,'010200000100100'):('C5',(0,3,2,1,4)),
}

@lru_cache(None)
def repair_spec(kind):
    caps={'C5':C5,'theta':build(THETA,(1,2,2)),'path':expanded_path()}
    return spectra(caps[kind])

def repair(key,b,f):
    need=REPAIR.get(key)
    if need is None:
        return False
    kind,p=need
    a,v=repair_spec(kind)
    return relabel(a,p)<=b and relabel(v,p)<=f

def test_repair():
    p=(0,1,4,3,2)
    check(relabel({(1,2,4)},p)=={(1,2,16)}, 'individual column action')
    g=build(K33,(0,0,1,0,2,0,2,0,0))
    b,f=spectra(g)
    key=(11,0,'001020200')
    check(repair(key,b,f) and not repair(key,set(),f) and not repair(key,b,set()),'connected fallback inclusions')
    a,v=repair_spec('path')
    b,f=spectra(P3)
    check(a<=b and v<=f and len(a)>0 and len(v)>0 and len(set(expanded_path()[2]))==5,'inflated terminals')
    return True

def table(n,cos,dump=False):
    tally = [0,0,0,0]
    robust_count = 0
    repaired_keys = set()
    h = hashlib.sha256()
    for idx,co in enumerate(cos):
        for w in good_loads(co):
            b,f = spectra(build(co,w))
            qb,qf = wire_mask(b,f)
            rob=robust(qb & qf)
            robust_count += rob
            if not rob and n>=11:
                key=(n,idx,''.join(map(str,w)))
                check(repair(key,b,f),'missing connected repair: '+str(key))
                repaired_keys.add(key)
            vals = (len(b),len(f),qb,qf)
            h.update((str((idx,w,vals))+"\n").encode("ascii"))
            tally[0] += 1
            tally[1] += not (qb & qf)
            tally[2] += not qb
            tally[3] += not qf
            if dump:
                z = [sum(1<<j for j,r in enumerate(sorted(u)) if r in s) for u,s in ((UB,b),(UF,f))]
                print('ROW',n,idx,''.join(map(str,w)),format(z[0],'x'),format(z[1],'x'),qb,qf)
    check(repaired_keys=={k for k in REPAIR if k[0]==n},'exact exception inventory')
    return tuple(tally),h.hexdigest(),robust_count

def test_local():
    check((len(UB),len(UF)) == (56,380),'universe')
    for r in UB:
        check(len(r)==6 and all(sum(bool((1<<j)&m) for m in r)==2 for j in range(5)), 'BF port total')
    tab = matchings(*C5)
    expected = {1:[10],2:[20],4:[9],7:[8],8:[18],14:[16],16:[5],19:[4],25:[2],28:[1],31:[0]}
    check(tab==expected,'tiling ports and edges')
    for g,size in ((C5,(16,145)),(P3,(10,72)),(build(THETA,(1,2,2)),(26,224)),(build(K4,(0,0,1,2,1,1)),(37,281))):
        s = spectra(g)
        check(tuple(map(len,s))==size and s==dual_spectra(g),'bundle transfer')
    return True

def test_caps():
    w = tuple(wires())
    check(len(w)==10 and all((len(b),len(f))==(6,37) for b,f in w),'wire universe')
    check(spectra(KITE) == w[9], 'closed wire gadget')
    b,f=spectra(C5)
    miss=sorted((len(u-b),len(v-f)) for u,v in w)
    check(miss==[(3,15)]*5+[(5,27)]*5,'wire not dominated by C5')
    p=cap_specs(P3)
    bad=sorted((len(u-b),len(v-f)) for u,v in p)
    check(bad==[(4,23)]*5+[(7,40)]*5+[(9,57)]*5,'all smaller connected caps')
    return True

def test_gen():
    check(list(factors(10))==[(3,3,4),(3,7),(4,6),(5,5),(10,)],'2-factor generation')
    check(len(list(complements((0,1,2,3),{(0,1)})))==2,'matching generation')
    g=build(THETA,(1,2,2))
    check(g==(7,((0,2),(2,1),(0,3),(3,4),(4,1),(0,5),(5,6),(6,1)),(2,3,4,5,6)), 'subdivision')
    check(len(set(weakcomp(5,6)))==252 and all(sum(w)==5 for w in weakcomp(5,6)) and len(orbit_maps(THETA))==6,'compositions/orbits')
    check(len(core_list(6))==2 and sorted(len(orbit_maps(c)) for c in core_list(6))==[12,72], 'cubic cores')
    check(next(isomaps(adjacency(K33),adjacency(PRISM)),None) is None,'nonisomorphism')
    check([len(x) for x in adjacency(K4)]==[3]*4,'adjacency')
    return True

def test_cut():
    check(tests(THETA)==[((0,1),3),((0,2),3),((1,2),3),((0,1,2),5)],'kernel inequalities')
    check(list(good_loads(THETA))==[(1,2,2)],'theta orbits')
    for co in (THETA,K4):
        direct=[x for x in loads_for(co) if pole_ok(build(co,x))]
        check(list(good_loads(co))==direct,'direct local cut test')
    check(not pole_ok(build(THETA,(0,0,5))) and pole_ok(build(THETA,(1,2,2))), 'cut senses')
    return True

def test_table():
    out=table(7,[THETA])
    check(out==((1,0,0,0),'d0fcfa72031252a32d3091b3ad19308cd92c89ba0ad90689278cccc58b763d74',0),'classified theta')
    b,f = spectra(build(THETA,(1,2,2)))
    check(wire_mask(b,f)==(192,192),'two good wire pairs')
    return True

def test_named():
    gs=named_graphs()
    check(sorted(bonds5(gs['P10']))==[31,167,313,334,355,428], 'all Petersen cyclic five-bonds')
    check(len(gs['J5'])==30 and len(gs['J7'])==42 and len(gs['B1/19669'])==27, 'graph source')
    check(len(decode('Bw'))==3 and len(decode('B?'))==0, 'graph6')
    check(reach([2,5,2,0],15)==7 and reach([2,5,2,0],5)==1,'connectivity')
    z=fragment(gs['P10'],31)
    check(z==(5,[(0,1),(1,2),(2,3),(3,4),(4,0)],[0,1,2,3,4]),'shore restriction')
    return True

def test_hosts():
    d=named_tables('P10')
    check(d=={'P10':[((5,16,145),6)]},'census/Petersen')
    p=named_graphs()['P10']
    a,b=spectra(fragment(p,31))
    c,d=spectra(fragment(p,992))
    check(a & c == {(1,2,4,8,16,31)} and len(b & d)==20, 'matched boundary labels')
    return True

# END MATHEMATICAL IMPLEMENTATION
MUTATIONS = [
    ("repair","sum(1<<p[i] for i in range(5)","sum(1<<i for i in range(5)"),
    ("repair","return relabel(a,p)<=b and relabel(v,p)<=f","return relabel(a,p)<=b or relabel(v,p)<=f"),
    ("repair","edge.extend(((4,10),(9,10)))","edge.extend(((2,10),(9,10)))"),
    ("robust","len(p)>=3","len(p)>=2"),
    ("robust","bool(p[0] & p[1])","not bool(p[0] & p[1])"),
    ("local","bits(i) % 2 == 1","bits(i) % 2 == 0"),
    ("local","if not (r[0] & r[1] & r[2])","if not (r[0] | r[1] | r[2])"),
    ("local","2 - bool(x & a) - bool(x & b)","1 - bool(x & a) - bool(x & b)"),
    ("local","port | (1 << i)","port ^ 0"),
    ("local","inner | (1 << i)","inner | 1"),
    ("local","return two == full","return two == 0"),
    ("local","two | (one & h)","two | (one | h)"),
    ("local","any(not (a & b & c)","any(not (a | b | c)"),
    ("local","fset.add(row)","fset.update(())"),
    ("local","ims.append((s,m | (s<<e)))","ims.append((s,m))"),
    ("local","if a & b & c:","if a | b | c:"),
    ("local","(full^two,full^one)","(full^one,full^two)"),
    ("caps","in (0,wire) and bits","in (0,) and bits"),
    ("caps","bits(m & (31 ^ wire)) == 1","bits(m & (31 ^ wire)) == 3"),
    ("caps","tuple(g[2][i] for i in p)","tuple(g[2][i] for i in range(5))"),
    ("caps","if z not in out:","if z in out:"),
    ("gen","ed.append((a, n))","ed.append((b, n))"),
    ("gen","ports.append(n)","ports.append(a)"),
    ("gen","yield (i,) + tail","yield (0,) + tail"),
    ("gen","range(least, n+1)","range(least+1, n+1)"),
    ("gen","if (a, b) not in blocked:","if (a, b) in blocked:"),
    ("gen","if not left:\n        yield ()","if len(left) < 3:\n        yield ()"),
    ("gen","if all((z in ag[x]) == (w in bg[y])","if all((z in ag[x]) != (w in bg[y])"),
    ("gen","for y in rest:","for y in list(rest)[:1]:"),
    ("gen","if any(next(isomaps(ag,bg),None) is not None for bg in adjs):","if not adjs:"),
    ("gen","& 1 for a,b in e)<3","& 1 for a,b in e)<4"),
    ("gen","adj[a].add(b)","adj[a].add(a)"),
    ("gen","adj[b].add(a)","adj[b].add(b)"),
    ("cut","min(counts.values()) >= 2","min(counts.values()) >= 3"),
    ("cut","5 - 3*len(counts)","6 - 3*len(counts)"),
    ("cut","if row in seen:","if row not in seen:"),
    ("cut","for i in cut) >= d","for i in cut) > d"),
    ("cut","inside >= nset and","inside > nset and"),
    ("cut","2 * inside < 5","2 * inside < 6"),
    ("cut","if all(e in ed for e in ee):","if False:"),
    ("cut","for p in autos):","for p in ()):"),
    ("table","if u <= b:","if b <= u:"),
    ("table","if v <= f:","if f <= v:"),
    ("table","tally[1] += not (qb & qf)","tally[1] += bool(qb & qf)"),
    ("table","tally[0] += 1","tally[0] += 2"),
    ("named","if bit == '1'","if bit == '0'"),
    ("named","format(ord(c)-63,'06b')","format((ord(c)-63)^1,'06b')"),
    ("named","adj[i] & S","adj[i] & 0"),
    ("named","while a:","while a and not seen:"),
    ("named","cross^star[v]","cross|star[v]"),
    ("named","S^shore[v]","S&shore[v]"),
    ("named","range(1,6):","range(1,3):"),
    ("named","ports.append(idx[a])","ports.append(0)"),
    ("named","inside.append((idx[a],idx[b]))","inside.append((idx[b],idx[a]))"),
    ("hosts","if h[0] <= 15:","if h[0] <= 4:"),
    ("hosts","rows.append((h[0],len(b),len(f)))","rows.append((h[0],len(f),len(b)))"),
    ("gen","if co == THETA:\n        return tuple(it.permutations(range(3)))","if co == THETA:\n        return [(0,1,2)]"),
]

EXPECTED = {
 7:(1,'d0fcfa72031252a32d3091b3ad19308cd92c89ba0ad90689278cccc58b763d74'),
 9:(4,'259d7428f9ba022dcf8188d6b2c9ff59df095066b29c5f3ce276b82ddcbc7b3a'),
 11:(25,'a62abfb56c136913cf293c43743662b3e6449888b4de7909c37b88bed373653e'),
 13:(240,'a68bf689eb4a00c690a7d8570be9ad7c9faae12a2b6b3c9355ce760696c0613e'),
 15:(3024,'3b8be86611b2d765ad00c8b05dbe73d2f652d77b1e56d29a3870eba75ce8e45b'),
}

def hygiene(p):
    raw=Path(p).read_bytes()
    check(not raw.startswith(b'\xef\xbb\xbf') and b'\r' not in raw,'encoding')
    check(max(map(len,raw.splitlines()))<=240,'width')
    t=ast.parse(raw.decode('utf-8'),feature_version=9)
    for x in ast.walk(t):
        check(not isinstance(x,ast.Assert) and type(x).__name__!='Match','AST')
        check(not (isinstance(x,ast.Attribute) and x.attr=='bit_count'),'API')
        check(not (isinstance(x,ast.Constant) and type(x.value) is float),'float literal')
        check(not (isinstance(x,ast.BinOp) and isinstance(x.op,ast.Pow) and isinstance(x.right,ast.UnaryOp) and isinstance(x.right.op,ast.USub)),'negative power')
    return raw.decode('utf-8')

def negatives(source):
    impl = source.split('# END MATHEMATICAL IMPLEMENTATION',1)[0]
    for idx,(group,old,new) in enumerate(MUTATIONS):
        check(impl.count(old)==1,'mutation anchor '+str(idx))
        scope={}
        exec(compile(impl.replace(old,new),'<source-mutant>','exec'),scope)
        try:
            scope['test_'+group]()
        except ValueError:
            continue
        raise RuntimeError('undetected '+str((idx,group,old)))
    return len(MUTATIONS)


ACC_MUTATIONS = [
    ('n,n+1','n,n+2'),
    ('ports.append(n)','ports.append(a)'),
    ("if not (x[0]&x[1]&x[2])","if not (x[0]|x[1]|x[2])"),
    ('2-int(bool(u&m))-int(bool(u&t))','1-int(bool(u&m))-int(bool(u&t))'),
    ('cnf.append(v)','cnf.append([-v[0]])'),
    ('col[:i]+col[i+1:]','col[:i]+col[i:]'),
    ('(1 if (mask>>j)&1 else -1)','(-1 if (mask>>j)&1 else 1)'),
    ('1+r*(ie+5)+ie+j','1+r*(ie+5)+j'),
    ('if any(not c for c in clauses):','if clauses:'),
    ('if not clauses:\n        return path','if not clauses:\n        return None'),
    ("if model is not None:\n                w=","if False:\n                w="),
    ('good.append(j)','good.append(j+1)'),
    ('all(sum(use(r,e) for e in inc)==1 for inc in adj)','True'),
    ("sum(1<<j for j in range(5) if use(r,len(ed)+j))==masks[r]","True"),
    ("count==2 if k==6 else count<=2","True"),
]

def acc_check(scope):
    a=scope
    row={'kernel':THETA,'loads':(1,2,2)}
    gg=a['data'](row)
    check((gg[0],tuple(gg[1]),tuple(gg[2]))==build(THETA,(1,2,2)), 'train subdiv')
    check(set(a['legal'](6))==UB and set(a['legal'](3))==UF,'train universe')
    for k in (6,3):
        clauses,adj=a['encoding'](C5,k)
        check(len(clauses)==(380 if k==6 else 70),'CNF size')
        if k==6:
            check(sum(len(c)==5 and all(x>0 for x in c) for c in clauses)==60,'exact lower-two column clauses')
        E=10
        pins=a['literals']((1,2,4),5)
        check(pins==[6,-7,-8,-9,-10,-16,17,-18,-19,-20,-26,-27,28,-29,-30],'signed assumptions')
        check(a['dpll']([[1,-2],[2],[-1,3]],[]) is not None and a['dpll']([[1],[-1]],[]) is None,'tiny CNF')
        out=a['project'](C5,k,True,True)
        check(out['indices']==([0,1] if k==6 else [0]),'train signed projection')
        for row,bad,why in [
            ((1,2,4),[[1,0], [2,20],[4,9]],'matching'),
            ((2,1,4),[[1,10],[2,20],[4,9]],'boundary'),
            ((1,1,1),[[1,10],[1,10],[1,10]],'count')]:
            model=[1+E*r+e for r,(m,bits0) in enumerate(bad) for e in range(E) if ((bits0+(m<<5))>>e)&1]
            try:
                a['audit_witness'](model,C5,3,adj,row)
            except ValueError:
                continue
            check(False,'accepted bad train witness: '+why)
    return True

def audit_acc(src):
    def load_source(s):
        d={'__name__':'train_test'}
        exec(compile(s,'<train-source>','exec'),d)
        return d
    acc_check(load_source(src))
    for i,(x,y) in enumerate(ACC_MUTATIONS):
        check(src.count(x)==1,'train mutation anchor '+str(i))
        try:
            acc_check(load_source(src.replace(x,y)))
        except ValueError:
            continue
        raise RuntimeError('train mutant survived '+str(i))
    return len(ACC_MUTATIONS)

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src=hygiene(__file__)
    acc=Path(__file__).with_name('accel_bf_fr_5cut_masks_train.py')
    if acc.is_file():
        print('TRAIN SOURCE MUTATIONS',audit_acc(hygiene(acc)))
    for f in (test_local,test_caps,test_gen,test_cut,test_table,test_named,test_hosts,test_robust,test_repair):
        f()
    print('SOURCE MUTATIONS',negatives(src))
    print('U_BF=56 U_FR=380; C5=16/145; wire+star=6/37; Petersen gluing=1/20')
    check(len(sys.argv)==1 or sys.argv[1:]==['--dump'],'usage: verify_bf_fr_5cut_masks.py [--dump]')
    dump=len(sys.argv)>1
    for n in (7,9,11,13,15):
        if n in (7,9,11):
            co={7:[THETA],9:[K4],11:[K33,PRISM]}[n]
            for c in co:
                for w in good_loads(c):
                    local=build(c,w)
                    check(spectra(local)==dual_spectra(local),'two independent transfer methods')
        else:
            co=core_list(n-5)
        check(len(co)=={7:1,9:1,11:2,13:4,15:14}[n],'kernel census')
        ans,sha,rob=table(n,co,dump)
        count,digest=EXPECTED[n]
        check(ans==(count,0,0,0) and sha==digest,'finite certificate')
        print('robust-pair criterion',n,rob)
        print('order',n,'kernels',len(co),'shores',ans[0],'no-common-cap',ans[1],sha)
    hosts=named_tables()
    check(hashlib.sha256(str(sorted(hosts.items())).encode('ascii')).hexdigest()=='cbedfc3cd320639f640224caa4cb7b91c942bc39c8a98052bc0b707785378c5c','all named cuts')
    for k in sorted(hosts):
        print(k,hosts[k])
    print('PASS finite 5-pole certificate; neither global conjecture is claimed')

if __name__=='__main__':
    main()
