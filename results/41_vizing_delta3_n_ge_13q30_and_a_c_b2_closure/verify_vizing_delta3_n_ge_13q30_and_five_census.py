import ast
import hashlib
import itertools
import sys
from pathlib import Path
from functools import lru_cache

def skeletons(r):
    ids = tuple(range(r))
    perm = tuple(itertools.permutations(ids))
    pop = [bin(m).count("1") for m in range(1 << r)]
    transform = [tuple(sum(1 << p[i] for i in ids if m & (1 << i)) for m in range(1 << r)) for p in perm]
    states = [(u, m) for u in (0, 1) for m in range(1 << r) if pop[m] <= 1 + u]
    branches = [(a, b) for a, b in itertools.combinations_with_replacement(states, 2) if not a[1] & b[1]]
    bmap = [{br: tuple(sorted((u, t[m]) for u, m in br)) for br in branches} for t in transform]
    cols = [(u, m) for u in (0, 1) for m in range(1 << r) if 2 <= pop[m] <= 2 + u]
    for yy in itertools.combinations_with_replacement(cols, r - 1):
        remaining = 3 - sum(u for u, m in yy)
        if remaining < 0:
            continue
        unions = [0]
        for u, m in yy:
            unions += [z | m for z in unions]
        if any(pop[mask] <= bin(i).count("1") for i, mask in enumerate(unions) if i):
            continue
        images = [tuple(sorted((u, t[m]) for u, m in yy)) for t in transform]
        if min(images) < yy:
            continue
        stab = [bmap[j] for j, o in enumerate(images) if o == yy]
        demand = tuple(3 - sum((m >> i) & 1 for u, m in yy) for i in ids)
        if min(demand) < 0:
            continue
        for triple in triples(branches, remaining, demand):
            if any(tuple(sorted(b[br] for br in triple)) < triple for b in stab):
                continue
            ends = tuple(p for branch in triple for p in branch)
            core = [(0, 1), (2, 3), (4, 5)] + [(i, 6 + j) for i, (_, m) in enumerate(ends) for j in ids if m & (1 << j)]
            core += [(6 + r + i, 6 + j) for i, (_, m) in enumerate(yy) for j in ids if m & (1 << j)]
            locs = list(range(6)) + [6 + r + j for j in range(r - 1)]
            slots = tuple(v for v, (u, _) in zip(locs, ends + yy) if not u)
            direct = tuple(v for v in locs for _ in range(3 - int(v in slots) - sum(v in e for e in core)))
            yield yy, ends, tuple(core), direct, slots

def triples(branches, remaining, demand):
    digits = [sum(1 << (2 * j) for j in range(len(demand)) if (a[1] | b[1]) & (1 << j)) for a, b in branches]
    abn = [a[0] + b[0] for a, b in branches]
    lookup = {}
    for i, (a, m) in enumerate(zip(abn, digits)):
        lookup.setdefault((a, m), []).append(i)
    want = sum(v << (2 * i) for i, v in enumerate(demand))
    for i, first in enumerate(branches):
        for j in range(i, len(branches)):
            key = (remaining - abn[i] - abn[j], want - digits[i] - digits[j])
            for k in lookup.get(key, ()):
                if k >= j:
                    yield first, branches[j], branches[k]

def sleeves(slots):
    if not slots:
        yield ()
        return
    a = slots[0]
    yield from sleeves(slots[1:])
    for j, b in enumerate(slots[1:], 1):
        if a < 6 and (a ^ 1) == b:
            continue
        for rest in sleeves(slots[1:j] + slots[j + 1:]):
            yield ((a, b),) + rest

def attach(core, direct, slots, pairs):
    edge = list(core)
    last = max(max(e) for e in core) + 1
    for a, b in pairs:
        edge.extend([(a, last), (b, last)])
        last += 1
    port = list(direct)
    for a in slots:
        if not any(a in p for p in pairs):
            edge.append((a, last))
            port.append(last)
            last += 1
    return tuple(edge), tuple(port)

@lru_cache(None)
def orbits(n):
    out = []
    for w in itertools.product(range(3), repeat=n):
        if not w or (w[0] == 0 and (2 not in w or (1 in w and w.index(1) < w.index(2)))):
            out.append(w)
    return tuple(out)

@lru_cache(65536)
def name(w):
    a = {}
    return tuple(a.setdefault(c, len(a)) for c in w)

def feasible(edges, ports, w):
    live = [0] * (1 + max(list(ports) + [x for e in edges for x in e]))
    for a, c in zip(ports, w):
        flag = 1 << c
        if live[a] & flag:
            return False
        live[a] |= flag
    todo = list(edges)
    def visit(k):
        if k == len(todo):
            return True
        chosen, domain = k, 7
        for j in range(k, len(todo)):
            a, b = todo[j]
            d = 7 ^ (live[a] | live[b])
            if d == 0:
                return False
            if bin(d).count("1") < bin(domain).count("1"):
                chosen, domain = j, d
        todo[chosen], todo[k] = todo[k], todo[chosen]
        a, b = todo[k]
        while domain:
            t = domain & -domain
            domain ^= t
            live[a] ^= t
            live[b] ^= t
            if visit(k + 1):
                return True
            live[a] ^= t
            live[b] ^= t
        todo[chosen], todo[k] = todo[k], todo[chosen]
        return False
    return visit(0)

@lru_cache(None)
def diagrams(m):
    def split(ids):
        if not ids:
            yield (), ()
            return
        i = ids[0]
        for pairs, singles in split(ids[1:]):
            yield pairs, (i,) + singles
        for j in ids[1:]:
            for pairs, singles in split(tuple(k for k in ids[1:] if k != j)):
                yield ((i, j),) + pairs, singles
    allbits = (1 << (1 << m)) - 1
    planes = [sum(1 << x for x in range(1 << m) if x & (1 << i)) for i in range(m)]
    out = []
    for pairs, singles in split(tuple(range(m))):
        cube = allbits
        for i, j in pairs:
            cube &= planes[i] ^ planes[j]
        lo, hi = cube, cube
        for i in singles:
            lo &= ~planes[i]
            hi &= planes[i]
        out.append((cube, lo | hi))
    return tuple(out)

@lru_cache(10)
def sheets(n, d):
    indexing = {w: i for i, w in enumerate(orbits(n))}
    result = []
    for mask in range(1 << n):
        active = [i for i in range(n) if mask & (1 << i)]
        idxs = []
        for x in range(1 << len(active)):
            word = [2] * n
            for k, i in enumerate(active):
                word[i] = ((x >> k) & 1) ^ int(i < d)
            idxs.append(indexing[name(tuple(word))])
        result.append((len(active), tuple(idxs)))
    return tuple(result)

def stable(bad, d):
    if not bad:
        return set()
    n = len(next(iter(bad)))
    words = orbits(n)
    on = bytearray(int(w in bad) for w in words)
    while any(on):
        new = bytearray(on)
        for m, row in sheets(n, d):
            bits = sum(1 << i for i, idx in enumerate(row) if on[idx])
            if not bits:
                continue
            surviving = 0
            for cube, hits in diagrams(m):
                if cube & bits == cube:
                    surviving |= hits
            removed = bits & ~surviving
            while removed:
                v = removed & -removed
                new[row[v.bit_length() - 1]] = 0
                removed ^= v
        if new == on:
            break
        on = new
    return {w for w, yes in zip(words, on) if yes}

def raw_signature(edges, ports):
    n = 1 + max(max(e) for e in edges)
    adj = [[] for _ in range(n)]
    for i, (a, b) in enumerate(edges):
        adj[a].append((b, i))
        adj[b].append((a, i))
    seen, parent, order, tree, roots = set(), {}, [], set(), []
    for root in range(n):
        if root in seen:
            continue
        roots.append(root)
        stack = [root]
        seen.add(root)
        while stack:
            v = stack.pop()
            order.append(v)
            for u, i in adj[v]:
                if u not in seen:
                    seen.add(u)
                    parent[u] = v
                    tree.add(i)
                    stack.append(u)
    chord = [e for i, e in enumerate(edges) if i not in tree]
    terms = [0] * n
    for i, a in enumerate(ports):
        terms[a] ^= 1 << i
    for i, (a, b) in enumerate(chord, len(ports)):
        terms[a] ^= 1 << i
        terms[b] ^= 1 << i
    for v in reversed(order):
        if v in parent:
            terms[parent[v]] ^= terms[v]
    nport = len(ports)
    if nport != 9:
        raise ValueError("nine raw ports required")
    tail = (1 << nport) - 1
    allbits = (1 << (3 ** nport)) - 1
    start = allbits
    for v in roots:
        start &= charge(terms[v] & tail)[0]
    treecuts = [(terms[v] >> nport, charge(terms[v] & tail)) for v in parent]
    out = 0
    for colors in itertools.product(range(1, 4), repeat=len(chord)):
        x = sum(1 << j for j, c in enumerate(colors) if c & 1)
        y = sum(1 << j for j, c in enumerate(colors) if c & 2)
        live = start
        for mask, forbidden in treecuts:
            c = (bin(x & mask).count("1") & 1) + ((bin(y & mask).count("1") & 1) << 1)
            live &= ~forbidden[c]
            if not live:
                break
        out |= live
    return out

@lru_cache(512)
def charge(mask):
    allbits = (1 << (3 ** 9)) - 1
    low, high = 0, 0
    for j in range(9):
        if mask & (1 << j):
            axis = planes(j)
            step = 3 ** j
            z = axis << (2 * step)
            low ^= axis | z
            high ^= (axis << step) | z
    return (allbits & ~(low | high), low & ~high, high & ~low, low & high)

@lru_cache(None)
def planes(j):
    step = 3 ** j
    allbits = (1 << (3 ** 9)) - 1
    span = (1 << (3 * step)) - 1
    return ((1 << step) - 1) * (allbits // span)

def relation(sig, direct, slots, pairs):
    for a, b in pairs:
        i, j = len(direct) + slots.index(a), len(direct) + slots.index(b)
        p, q = 3 ** i, 3 ** j
        out = 0
        for c, e in itertools.permutations(range(3), 2):
            out |= (sig >> (p * c + q * e)) & planes(i) & planes(j)
        sig = out
    singles = []
    for k, v in enumerate(slots, len(direct)):
        if not any(v in pair for pair in pairs):
            singles.append(k)
            step = 3 ** k
            x = sig & planes(k)
            y = (sig >> step) & planes(k)
            z = (sig >> (2 * step)) & planes(k)
            sig = (y | z) | ((x | z) << step) | ((x | y) << (2 * step))
    axes = tuple(range(len(direct))) + tuple(singles)
    indices = projected(axes)
    data = sig.to_bytes((3 ** 9 + 7) >> 3, "little")
    return {w for w, i in zip(orbits(len(axes)), indices) if data[i >> 3] & (1 << (i & 7))}

@lru_cache(512)
def projected(axes):
    return tuple(sum(c * (3 ** j) for c, j in zip(w, axes)) for w in orbits(len(axes)))

def classify(edges, ports, direct, good=None):
    worlds = orbits(len(ports))
    if good is None:
        good = {w for w in worlds if feasible(edges, ports, w)}
    if not good:
        return "empty", (), ()
    if len(good) == len(worlds):
        return "full", (), ()
    bad = stable(set(worlds) - good, direct)
    if not bad:
        return "game", (), ()
    for i in range(len(edges)):
        card = edges[:i] + edges[i + 1:]
        if not any(feasible(card, ports, w) for w in bad):
            return "deck", (i,), bad
    return "open", (), bad

def tree_lifts(edges, ports, allowed):
    d = len(ports) - 1
    start = max(max(e) for e in edges) + 1
    for s in range(1, len(allowed) + 1):
        if s > 5:
            raise ValueError("tree cap")
        verts = tuple(range(start + 1, start + 1 + s))
        paths = [tuple((verts[i], verts[i + 1]) for i in range(s - 1))]
        if s >= 4:
            paths.append(((verts[0], verts[1]), (verts[0], verts[2]), (verts[0], verts[3])) + tuple((verts[i - 1], verts[i]) for i in range(4, s)))
        for skeleton in paths:
            for p in range(min(2, s) + 1):
                for cuts in itertools.combinations(verts, p):
                    room = tuple(3 - int(i in cuts) - sum(i in e for e in skeleton) for i in verts)
                    t = sum(room)
                    for roots in itertools.permutations(allowed, t):
                        at = tuple(i for i, num in zip(verts, room) for _ in range(num))
                        incid = tuple(zip(roots, at))
                        if tuple(sorted(incid, key=lambda pair: (pair[1], pair[0]))) != incid:
                            continue
                        ext = list(edges) + [(start, ports[-1])] + [(start, u) for u in cuts]
                        ext += [(v, ports[j]) for j, v in incid]
                        if len(set((v, ports[j]) for j, v in incid)) != len(incid):
                            continue
                        if any(v == z and tuple(sorted((ports[j], ports[k]))) in {tuple(sorted(e)) for e in edges} for (j, v), (k, z) in itertools.combinations(incid, 2)):
                            continue
                        slots = tuple(range(verts[-1] + 1, verts[-1] + s))
                        for j, u in enumerate(slots):
                            ext.extend([(u, skeleton[j][0]), (u, skeleton[j][1])])
                        dirs = tuple(ports[j] for j in range(d) if j not in roots) + (start,) * (2 - p)
                        for pair in sleeves(slots):
                            ed, pp = attach(tuple(ext), dirs, slots, pair)
                            yield ed, pp

def profile(bad, d):
    return frozenset(sum(1 << j for j in range(d) if w[j] == w[-1]) for w in bad if len(set(w[d:])) == 1)

def direct_pair(bad):
    return tuple((a, b) for a, b in itertools.combinations(range(3), 2) if all(w[a] != w[b] for w in bad))

def lifted(ed, po, allowed):
    tally = [0] * 5
    for e, p in tree_lifts(ed, po, allowed):
        if len(p) == 1:
            tally[0] += 1
        elif len(p) == 3 and feasible(e, p, (0, 1, 2)):
            tally[1] += 1
        elif len(p) == 3:
            words = {w for w in orbits(3) if feasible(e, p, w)}
            if not words:
                tally[2] += 1
            elif all(v in set(po[:-1]) | {max(max(f) for f in ed) + 1} for v in p) and direct_pair(set(orbits(3)) - words):
                tally[3] += 1
            else:
                tally[4] += 1
        else:
            tally[4] += 1
    return tuple(tally)


from itertools import combinations, combinations_with_replacement, permutations, product
B2 = {frozenset(x) for x in ((0,3),(0,4),(2,3),(2,4),(3,4))}
D2 = (0,2,3,4,4)


def k2_forests(s):
    for sizes in combinations_with_replacement(range(1,s-1),3):
        if sum(sizes)!=s:
            continue
        choices=[];at=0
        for n in sizes:
            if n==4:
                choices.append([[(at,at+1),(at+1,at+2),(at+2,at+3)], [(at,at+1),(at,at+2),(at,at+3)]])
            else:
                choices.append([[(at+i,at+i+1) for i in range(n-1)]])
            at+=n
        for rows in product(*choices):
            yield tuple(e for es in rows for e in es), tuple(k for k,n in enumerate(sizes) for _ in range(n))


def k2_assign(E,L):
    s=len(L);deg=[0]*s
    for a,b in E:
        deg[a]+=1;deg[b]+=1
    for pos in product(range(-1,s),repeat=5):
        if (pos[3]>=0 and pos[3]==pos[4]) or (pos[1]>=0 and pos[1]==pos[2]):
            continue
        D=[set() for _ in range(3)]
        a=[[] for _ in L];room=[3-d for d in deg]
        for x,v in enumerate(pos):
            if v>=0:
                a[v].append(x);room[v]-=1;D[L[v]].add(x)
        if min(room)<0 or sum(room)>7:
            continue
        eligible=[k for k in range(3) if all(D[j] for j in range(3) if j!=k)]
        allowed=[]
        for k in eligible:
            i,j=[v for v in range(3) if v!=k]
            if all(frozenset((x,y)) in B2 for x in D[i] for y in D[j]):
                allowed.append(k)
        if not allowed:
            continue
        for r in range(max(0,sum(room)-4),4):
            for Z in combinations([v for v in range(s) if room[v]>0],r):
                roots=set(L[v] for v in Z)&set(eligible)
                if not roots or roots-set(allowed):
                    continue
                rem=[room[v]-(v in Z) for v in range(s)]
                if max(rem)>2:
                    continue
                two=[v for v in range(s) if rem[v]==2];one=[v for v in range(s) if rem[v]==1]
                if len(two)>2:
                    continue
                for w in product((5,6),repeat=len(one)):
                    if max(w.count(5),w.count(6))+len(two)>2:
                        continue
                    A=[x[:] for x in a]
                    for v in Z:A[v].append(7)
                    for v in two:A[v].extend((5,6))
                    for v,x in zip(one,w):A[v].append(x)
                    yield tuple(tuple(sorted(x)) for x in A)


def k2_graph(E,A):
    n=len(A)
    ed=[(0,1),(2,3),(4,5),(1,6),(3,6),(5,6),(0,7),(5,7),(1,8),(2,9),(8,10),(9,11)]
    used=[0]*8
    for v,st in enumerate(A):
        for x in st:
            used[x]+=1;ed.append((13+v,D2[x] if x<5 else 10+x-5))
    port=[D2[x] for x in range(5) if not used[x]]
    for x,c in ((5,2),(6,2),(7,3)):
        port.extend([10+x-5]*(c-used[x]))
    nv=13+n
    for a,b in E:
        ed.extend(((13+a,nv),(13+b,nv),(nv,nv+1)))
        port.append(nv+1);nv+=2
    return nv,tuple(ed),tuple(port)


def k2_color(n,E,P,w):
    use=[0]*n
    for v,c in zip(P,w):
        if use[v]&(1<<c):
            return False
        use[v]|=1<<c
    def dfs(todo):
        if not todo:
            return True
        j,m=min(((j,7&~(use[a]|use[b])) for j,(a,b) in enumerate(todo)),key=lambda p:bin(p[1]).count('1'))
        a,b=todo[j]
        while m:
            z=m&-m;m^=z;use[a]|=z;use[b]|=z
            ans=dfs(todo[:j]+todo[j+1:])
            use[a]^=z;use[b]^=z
            if ans:
                return True
        return False
    return dfs(tuple(E))


def k2_census():
    tally=[];bad=[]
    for s in range(3,7):
        for E,L in k2_forests(s):
            es={tuple(sorted(e)) for e in E}
            aut=[p for p in permutations(range(s)) if {tuple(sorted((p[a],p[b]))) for a,b in E}==es]
            count=canon=fail=0
            for A in k2_assign(E,L):
                count+=1
                if any(tuple(A[p[i]] for i in range(s))<A for p in aut):
                    continue
                canon+=1
                n,e,p=k2_graph(E,A)
                if not k2_color(n,e,p,(0,1,2)):
                    fail+=1
                    rel=tuple(w for w in product(range(3),repeat=3) if k2_color(n,e,p,w))
                    bad.append((s,E,A,p,rel))
            tally.append((s,len(E),count,canon,fail))
    return tuple(tally),tuple(bad)


from itertools import permutations
from collections import Counter
def c1_trees(r):
 if r<4: yield tuple((i,i+1) for i in range(r-1))
 else:
  yield ((0,1),(1,2),(2,3))
  yield ((0,1),(0,2),(0,3))
def c1_skeleton(r,inside):
 for E in c1_trees(r):
  es=set(E)
  aut=[p for p in permutations(range(r)) if {tuple(sorted((p[a],p[b]))) for a,b in E}==es]
  for marked in range(len(E)) if inside else (-1,):
   if inside and any(tuple(sorted((p[E[marked][0]],p[E[marked][1]])))<E[marked] for p in aut):continue
   perms=[p for p in aut if not inside or tuple(sorted((p[E[marked][0]],p[E[marked][1]])))==E[marked]]
   deg=[0]*r
   for a,b in E:deg[a]+=1;deg[b]+=1
   vals=[i for i in range(r) for _ in range(3-deg[i])]+[-1]*(4-r)
   def norm(t):
    return tuple(sorted(tuple(sorted(t[i:i+2])) for i in (0,2,4)))
   for B in sorted({norm(arr) for arr in permutations(vals) if all(arr[i]!=arr[i+1] or arr[i]==-1 for i in (0,2,4))}):
    if any(norm(tuple(p[v] if v>=0 else -1 for br in B for v in br))<B for p in perms):continue
    ends=tuple(x for b in B for x in b)
    core=[(0,1),(2,3),(4,5)]+[(i,6+x) for i,x in enumerate(ends) if x>=0]
    for j,(a,b) in enumerate(E):core.extend(((6+a,6+r+j),(6+b,6+r+j)))
    d=tuple(i for i,x in enumerate(ends) if x==-1)
    slot=tuple(range(6))+tuple(6+r+j for j in range(r-1) if j!=marked)
    dummy=6+r+marked if inside else None
    yield (E,marked,B),tuple(core),d,slot,dummy

def c1_signature(co,d,sl,dm):
    sig=raw_signature(co,d+sl+((dm,) if dm is not None else ()))
    if dm is not None:
        j=len(d)+len(sl);step=3**j
        sig=(sig|(sig>>step)|(sig>>(2*step)))&planes(j)
    return sig


def c1_gate(inside,r):
    hist=Counter();bases=0
    for desc,co,d,sl,dm in c1_skeleton(r,inside):
        bases+=1
        sig=c1_signature(co,d,sl,dm)
        for ps in sleeves(sl):
            e,p=attach(co,d,sl,ps)
            state,card,bad=classify(e,p,len(d),relation(sig,d,sl,ps))
            hist[state]+=1
    return (bases,*(hist[k] for k in ("full","game","empty","deck","open")))


@lru_cache(None)
def fivecaps(d):
    caps = []
    for seq in sorted(set(itertools.permutations((0, 0, 1, 2, 2)))):
        for bank in itertools.product((0, 1), repeat=3):
            flaws = [0, 0]
            for a, b in ((0, 1), (1, 2)):
                if bank[a] == bank[b]:
                    flaws[bank[a]] += 1
            for j, v in enumerate(seq):
                if bank[v] == int(j >= d):
                    flaws[bank[v]] += 1
            if max(flaws) <= 1:
                break
        else:
            continue
        words = frozenset(w for w in orbits(5) if feasible(((0, 1), (1, 2)), seq, w))
        caps.append(words)
    return tuple(caps)

def one_lifts(e, p, ids, oracle=None):
    tally = Counter()
    start = 1 + max(max(t) for t in e)
    for ex, pp in tree_lifts(e, p, ids):
        if len(pp) == 1:
            tally["bridge"] += 1
            continue
        d = sum(x in set(p[:-1]) | {start} for x in pp)
        if oracle is None and len(pp) == 3 and feasible(ex, pp, (0, 1, 2)):
            tally["star"] += 1
            continue
        good = oracle(ex, pp) if oracle is not None else {w for w in orbits(len(pp)) if feasible(ex, pp, w)}
        if len(pp) == 3 and (0, 1, 2) in good:
            tally["star"] += 1
        elif not good:
            tally["empty"] += 1
        else:
            bad = stable(set(orbits(len(pp))) - good, d)
            if not bad:
                tally["repair"] += 1
            elif len(pp) == 5 and any(not (words & bad) for words in fivecaps(d)):
                tally["cap"] += 1
            elif classify(ex, pp, d, good)[0] == "deck":
                tally["deck"] += 1
            else:
                tally["unresolved"] += 1
    return tuple(sorted(tally.items()))

def census(r):
    from collections import Counter
    h, extra, rest = Counter(), Counter(), []
    for i, (_, _, c, d, sl) in enumerate(skeletons(r)):
        sig = raw_signature(c, d + sl)
        for pair in sleeves(sl):
            e, p = attach(c, d, sl, pair)
            state, _, bad = classify(e, p, len(d), relation(sig, d, sl, pair))
            h[state] += 1
            if state != "open":
                continue
            if r == 3:
                check(len(p) == 5, "three-row port count")
                marks = profile(bad, len(d))
                check(0 not in marks, "zero-root word")
                ids = tuple(j for j in range(4) if (1 << j) in marks)
                check(len(ids) <= 3, "tree size")
                extra["trees"] += bool(ids)
                lifts = lifted(e, p, ids)
                for j, num in enumerate(lifts):
                    extra[str(j)] += num
            elif r == 4:
                if len(p) == 3:
                    check(bool(direct_pair(bad)), "three direct ports")
                    extra["direct"] += 1
                else:
                    check(len(p) == 5 and min(bin(k).count("1") for k in profile(bad, 3)) >= 2, "two roots")
                    extra["roots"] += 1
            elif r == 1:
                rest.append((i, pair, len(bad)))
    return dict(sorted(h.items())), dict(sorted(extra.items())), rest

from itertools import permutations, combinations
def tight_block_demo(d):
    P=tuple(permutations(range(d)))
    masks=[1<<j for j in range(d)]
    profiles=set();count=0
    def rec(row):
        nonlocal count
        if row==d-1:
            miss=tuple(((((1<<d)-1)^m).bit_length()-1) for m in masks)
            profiles.add(miss);count+=1
            return
        for p in P:
            if any(masks[j]&(1<<p[j]) for j in range(d)):
                continue
            for j in range(d):masks[j]|=1<<p[j]
            rec(row+1)
            for j in range(d):masks[j]^=1<<p[j]
    rec(1)
    return count,tuple(sorted(profiles))

# END CORE
class CheckError(RuntimeError):
    pass

def check(value, label):
    if not value:
        raise CheckError(label)

def token(value):
    return hashlib.sha256(repr(value).encode("utf-8")).hexdigest()

def probe(g, family):
    if family == "tight_block_demo":
        return token(tuple(g[family](d) for d in (3, 4, 5)))
    if family == "census":
        return token(g["census"](1))
    if family == "profile":
        return token(sorted(g[family]({(0, 0, 1, 2, 2), (0, 1, 2, 2, 1), (0, 1, 2, 0, 0)}, 3)))
    if family == "fivecaps":
        return token(tuple(tuple(sorted(words) for words in g[family](d)) for d in range(6)))
    if family == "one_lifts":
        _, _, c, d, sl = next(g["skeletons"](1))
        e, p = g["attach"](c, d, sl, ((1, 2),))
        return token(g[family](e, p, (3, 4, 5)))
    if family in ("c1_trees", "c1_skeleton"):
        return token(tuple(tuple(g["c1_skeleton"](r, i)) for r in range(1, 5) for i in (False, True)))
    if family == "c1_signature":
        _, c, d, sl, dm = next(g["c1_skeleton"](2, True))
        return token(hashlib.sha256(g[family](c, d, sl, dm).to_bytes(2461, "little")).hexdigest())
    if family == "c1_gate":
        return token(g[family](True, 2))
    if family == "k2_forests":
        return token(tuple(tuple(g[family](s)) for s in range(3, 7)))
    if family == "k2_assign":
        return token(tuple(g[family]((), (0, 1, 2))))
    if family == "k2_graph":
        return token(g[family](((2, 3),), ((2, 3, 7), (4, 5, 7), (6, 7), (5, 6))))
    if family == "k2_color":
        return token((g[family](1, (), (0, 0), (0, 0)), g[family](2, ((0, 1),), (), ())))
    if family == "k2_census":
        return token(g[family]())
    if family in ("skeletons", "triples", "sleeves", "attach"):
        spec = []
        for r in (1, 2):
            for yy, ends, c, d, sl in g["skeletons"](r):
                modes = tuple((z, g["attach"](c, d, sl, z)) for z in g["sleeves"](sl))
                spec.append((yy, ends, c, d, sl, modes))
        return token(spec)
    if family in ("orbits", "name", "sheets", "diagrams", "stable", "profile", "direct_pair"):
        words = g["orbits"](5)
        samples = [w for i, w in enumerate(words) if i % 9 != 4]
        base = []
        for n in range(5):
            base.append((g["orbits"](n), tuple(g["name"](tuple((v + 1) % 3 for v in w)) for w in g["orbits"](n))))
            base.append(g["diagrams"](n))
        for d in (1, 3, 4):
            base.append(g["sheets"](5, d))
            base.append(sorted(g["stable"](set(samples), d)))
            base.append(sorted(g["profile"](set(samples), d)))
        base.append(g["direct_pair"]({(0, 1, 1), (0, 1, 2)}))
        return token(base)
    if family in ("feasible", "classify", "tree_lifts", "lifted"):
        a = list(g["skeletons"](1))
        t = []
        for i, pair in ((0, ((0, 2),)), (1, ((1, 2),)), (5, ((0, 2),))):
            _, _, c, d, sl = a[i]
            e, p = g["attach"](c, d, sl, pair)
            words = tuple(g["feasible"](e, p, w) for w in g["orbits"](7))
            state, card, bad = g["classify"](e, p, 6)
            t.append((words, state, card, sorted(bad)))
        _, _, c, d, sl = list(g["skeletons"](3))[223]
        e, p = g["attach"](c, d, sl, ((0, 9), (1, 2)))
        lifts = tuple(g["tree_lifts"](e, p, (0, 1, 3)))
        t.append((lifts, g["lifted"](e, p, (0, 1, 3))))
        return token(t)
    a = list(g["skeletons"](2))
    t = []
    for idx in (0, 10, 34):
        _, _, c, d, sl = a[idx]
        sig = g["raw_signature"](c, d + sl)
        t.append(hashlib.sha256(sig.to_bytes(2461, "little")).hexdigest())
        for pair in g["sleeves"](sl):
            t.append(tuple(sorted(g["relation"](sig, d, sl, pair))))
    t.append(g["projected"]((0, 1, 4, 7)))
    return token(t)

MUTATIONS = {
    'k2_forests': (
        ('range(1,s-1)', 'range(2,s-1)'),
        ('if n==4:', 'if n==5:'),
    ),
    'k2_assign': (
        ('if (pos[3]>=0 and pos[3]==pos[4]) or (pos[1]>=0 and pos[1]==pos[2]):', 'if (pos[3]>=0 and pos[3]==pos[4]):'),
        ('if not roots or roots-set(allowed):', 'if not roots:'),
    ),
    'k2_graph': (
        ('D2[x] if x<5 else 10+x-5', 'D2[x] if x<5 else 11+x-5'),
        ('port.append(nv+1)', 'port.append(nv)'),
    ),
    'k2_color': (
        ('if use[v]&(1<<c):', 'if False:'),
        ('if ans:', 'if not ans:'),
    ),
    'k2_census': (
        ('for s in range(3,7):', 'for s in range(3,6):'),
        ('canon+=1', 'canon+=2'),
    ),
    'c1_trees': (
        ('if r<4:', 'if r<=4:'),
        ('yield ((0,1),(0,2),(0,3))', 'yield ((0,1),(0,2),(2,3))'),
    ),
    'c1_skeleton': (
        ('or arr[i]==-1', 'or False'),
        ('if j!=marked', 'if True'),
    ),
    'c1_signature': (
        ('if dm is not None:', 'if False:'),
        ('(sig>>step)|(sig>>(2*step))', '(sig<<step)|(sig<<(2*step))'),
    ),
    'c1_gate': (
        ('bases+=1', 'bases+=2'),
        ('hist[state]+=1', 'hist[state]+=2'),
    ),
    'fivecaps': (
        ('if max(flaws) <= 1:', 'if max(flaws) < 1:'),
        ('int(j >= d)', 'int(j == d)'),
    ),
    'one_lifts': (
        ('tally["star"] += 1\n            continue', 'tally["empty"] += 1\n            continue'),
        ('tally["repair"] += 1', 'tally["cap"] += 1'),
    ),
    "tight_block_demo": (("if row==d-1:", "if row==d-2:"), ("rec(1)", "rec(2)")),
    "census": (("h[state] += 1","h[state] += 2"),("rest.append((i, pair, len(bad)))","rest.append((i, pair, 0))")),
    "skeletons": (("<= 1 + u]", "<= 1]"), ("if any(tuple(sorted(b[br] for br in triple)) < triple for b in stab):", "if False:")),
    "triples": (("if k >= j:", "if k > j:"), ("want - digits[i] - digits[j]", "want - digits[i]")),
    "sleeves": (("(a ^ 1) == b", "(a ^ 1) != b"), ("slots[1:j] + slots[j + 1:]", "slots[j + 1:]")),
    "attach": (("[(a, last), (b, last)]", "[(a, last), (a, last)]"), ("port.append(last)", "port.append(a)")),
    "orbits": (("w[0] == 0", "w[0] >= 0"), ("w.index(1) < w.index(2)", "True")),
    "name": (("a.setdefault(c, len(a))", "a.setdefault(c, 0)"), ("for c in w)", "for c in reversed(w))")),
    "feasible": (("if live[a] & flag:", "if False:"), ("d = 7 ^ (live[a] | live[b])", "d = 7 ^ live[a]")),
    "diagrams": (("cube &= planes[i] ^ planes[j]", "cube &= ~(planes[i] ^ planes[j])"), ("lo | hi", "lo & hi")),
    "sheets": (("int(i < d)", "int(i > d)"), ("idxs.append(indexing[name(tuple(word))])", "idxs.append(0)")),
    "stable": (("surviving |= hits", "surviving = hits"), ("if cube & bits == cube:", "if cube & bits:")),
    "raw_signature": (("start &= charge(terms[v] & tail)[0]", "start &= charge(terms[v] & tail)[1]"), ("live &= ~forbidden[c]", "live &= ~forbidden[0]")),
    "charge": (("low ^= axis | z", "low ^= axis"), ("high ^= (axis << step) | z", "high ^= axis | z")),
    "planes": (("return ((1 << step) - 1)", "return ((1 << step) - 2)"), ("allbits // span", "(allbits - 1) // span")),
    "relation": (("out |= (sig >>", "out &= (sig >>"), ("sig = (y | z) |", "sig = (y & z) |")),
    "projected": (("c * (3 ** j)", "c * (2 ** j)"), ("zip(w, axes)", "zip(reversed(w), axes)")),
    "classify": (('return "deck", (i,), bad', 'return "open", (i,), bad'), ('return "game", (), ()', 'return "full", (), ()')),
    "tree_lifts": (("range(min(2, s) + 1)", "range(min(2, s))"), ("if j not in roots", "if j in roots")),
    "profile": (("len(set(w[d:])) == 1", "len(set(w[d:])) > 1"), ("w[j] == w[-1]", "w[j] != w[-1]")),
    "direct_pair": (("w[a] != w[b]", "w[a] == w[b]"), ("range(3), 2", "range(2), 2")),
    "lifted": (("tally[1] += 1", "tally[2] += 1"), ("and direct_pair(set(orbits(3)) - words)", "and not direct_pair(set(orbits(3)) - words)")),
}

EXPECT = {
    "tight_block_demo": 'af197760d24d0940312d9f389f2be51eefa7766eaf8c0de6f63e1ce732d61251',
    "census": 'ff96dcfcc661e101e0d52d7279299e766e744f02a70f4c76234664aea45d687a',
    'c1_trees': 'bfd1f708d66dd826acbbb6a0474005988556dfb313638f67022bdff14cd3d05f',
    'c1_skeleton': 'bfd1f708d66dd826acbbb6a0474005988556dfb313638f67022bdff14cd3d05f',
    'c1_signature': '091edce49c37db21134ff7f71419d53fa53a2fc5484307c2bc8446260b7d5b52',
    'c1_gate': 'deadcc7a990672859dbefbc91077040c2d9fd0d9154e15daa3f9daaeeef9764c',
    'fivecaps': 'f94ecacdca7e2c5fbb2bf4d659d763f76e526f92cba149d1366aceebd6bd88ad',
    'one_lifts': 'e3a55cba7a83d034c7041b0e984e8a6a1ef0ba4337a3f91300877105b9271088',

    'k2_forests': 'ba1db95e75abf7346eadf9dce5fe549065d76ea5939a44bcbf353b6742d05f29',
    'k2_assign': '90e5434490d2c5e317d80b726db49daf7fe9c03a82566968057ab6579d1ff786',
    'k2_graph': 'a27f9ca5f978623b2457741a1d693c889b773ee39d051ee547bf522730653e22',
    'k2_color': 'd40be18e9798dd6290eb460d252c6c5ea2ac16f74e402555153a0fc4104f0c50',
    'k2_census': '2155a73f2777ca6d9af833870dfe997c04194c6b74f94e68d7780d70c32a9a81',

    'skeletons': '86496ddfdd7b588a2f166c7e7178fdb5c6cf7f682ee481aa7b4f67ae3ce28353',
    'triples': '86496ddfdd7b588a2f166c7e7178fdb5c6cf7f682ee481aa7b4f67ae3ce28353',
    'sleeves': '86496ddfdd7b588a2f166c7e7178fdb5c6cf7f682ee481aa7b4f67ae3ce28353',
    'attach': '86496ddfdd7b588a2f166c7e7178fdb5c6cf7f682ee481aa7b4f67ae3ce28353',
    'orbits': '4452e48248cb7b3fb1434e4c48a12d9997e4a26f8a9598c1e2006969a05ca1b4',
    'name': '4452e48248cb7b3fb1434e4c48a12d9997e4a26f8a9598c1e2006969a05ca1b4',
    'feasible': '97a3cf3dbaeed8c96ccf47c96f746d2c52478a8f878eb840888f8934ddbbd545',
    'diagrams': '4452e48248cb7b3fb1434e4c48a12d9997e4a26f8a9598c1e2006969a05ca1b4',
    'sheets': '4452e48248cb7b3fb1434e4c48a12d9997e4a26f8a9598c1e2006969a05ca1b4',
    'stable': '4452e48248cb7b3fb1434e4c48a12d9997e4a26f8a9598c1e2006969a05ca1b4',
    'raw_signature': '750c35e90bd2fe85d5270551237a1e53eeea999881f25778704ae791c17eed21',
    'charge': '750c35e90bd2fe85d5270551237a1e53eeea999881f25778704ae791c17eed21',
    'planes': '750c35e90bd2fe85d5270551237a1e53eeea999881f25778704ae791c17eed21',
    'relation': '750c35e90bd2fe85d5270551237a1e53eeea999881f25778704ae791c17eed21',
    'projected': '750c35e90bd2fe85d5270551237a1e53eeea999881f25778704ae791c17eed21',
    'classify': '97a3cf3dbaeed8c96ccf47c96f746d2c52478a8f878eb840888f8934ddbbd545',
    'tree_lifts': '97a3cf3dbaeed8c96ccf47c96f746d2c52478a8f878eb840888f8934ddbbd545',
    'profile': '923682bea6d517dc178d480c88e129e485ed902f4fa024866666658cd4ea6836',
    'direct_pair': '4452e48248cb7b3fb1434e4c48a12d9997e4a26f8a9598c1e2006969a05ca1b4',
    'lifted': '97a3cf3dbaeed8c96ccf47c96f746d2c52478a8f878eb840888f8934ddbbd545',
}
FULL = {
    1: 'ff96dcfcc661e101e0d52d7279299e766e744f02a70f4c76234664aea45d687a',
    2: '834b7cf5d181adc5a173778104e0613e4bd28cb71885726bf553a07bc95605ff',
    3: 'c49593217faa0c769b7ef64686aea2dce2a90ea0088d078c6f91e3a22af1d264',
    4: '4fc0a6efb0da04ae63d1001590e3cae785d2cf4f1d1e1c982f45537951d4097d',
}
def check_one(oracle=None):
    expect = {
        (0, ((1, 2),)): {"repair": 12, "star": 6},
        (0, ((0, 2),)): {"repair": 12, "star": 6},
        (1, ((0, 2),)): {"repair": 12, "star": 6},
        (2, ((0, 2),)): {"star": 6292, "bridge": 2424, "repair": 1684, "empty": 1498, "cap": 2},
        (3, ((0, 2),)): {"star": 312, "repair": 176, "empty": 82, "cap": 2},
        (3, ((0, 4),)): {"star": 362, "repair": 205, "empty": 96, "deck": 2, "cap": 2},
        (3, ((2, 4),)): {"star": 362, "repair": 205, "empty": 96, "deck": 2, "cap": 2},
        (4, ((0, 2),)): {}, (4, ((0, 4),)): {},
    }
    for i, (_, _, c, d, sl) in enumerate(skeletons(1)):
        for pair in sleeves(sl):
            if (i, pair) not in expect:
                continue
            e, p = attach(c, d, sl, pair)
            _, _, bad = classify(e, p, 6)
            marks = profile(bad, 6)
            check(0 not in marks, "zero direct roots")
            ids = tuple(j for j in range(6) if (1 << j) in marks)
            out = dict(one_lifts(e, p, ids, oracle))
            check(out == expect[i, pair], "one-tree lift " + str((i, pair, out)))
            print("one-tree", i, pair, out)
    print("All shared one-row orbits eliminated; no-share types 4/5 pass the separate two-sleeve gate.")

C1 = ((1,8,43,0,0,0),(2,206,121,3,0,0),(2,1122,6,0,0,0),(4,7986,5,1,0,0),
      (0,0,0,0,0,0),(2,62,39,1,0,0),(3,493,2,0,0,0),(7,3945,2,1,0,0))

def mutation_checks():
    src = Path(__file__).read_text(encoding="utf-8", errors="replace").split("# END CORE", 1)[0]
    parsed = ast.parse(src, feature_version=9)
    funcs = {n.name: ast.get_source_segment(src, n) for n in parsed.body if isinstance(n, ast.FunctionDef)}
    check(set(funcs) == set(MUTATIONS), "uncovered production function")
    killed = 0
    for key, edits in MUTATIONS.items():
        target = funcs[key]
        check(src.count(target) == 1, "whole function not unique: " + key)
        check(probe(globals(), key) == EXPECT[key], "baseline: " + key)
        for old, new in edits:
            check(target.count(old) == 1, "ambiguous anchor: " + key)
            g = {"check": check}
            exec(compile(src.replace(target, target.replace(old, new)), "<mutant>", "exec"), g)
            try:
                check(probe(g, key) == EXPECT[key], "semantic rejection")
            except CheckError:
                killed += 1
                continue
            raise CheckError("surviving mutation: " + key + " " + old)
    return killed

def reference():
    for _, _, c, d, sl in (next(skeletons(1)), next(itertools.islice(skeletons(2), 20, None))):
        sig = raw_signature(c, d + sl)
        for pair in sleeves(sl):
            e, p = attach(c, d, sl, pair)
            check(relation(sig, d, sl, pair) == {w for w in orbits(len(p)) if feasible(e, p, w)}, "independent projection")
    for i, axes in ((4, (7, 8)), (5, (6, 7))):
        _, _, c, d, sl = list(skeletons(1))[i]
        e, p = attach(c, d, sl, ())
        good = relation(raw_signature(c, d + sl), d, sl, ())
        state, _, bad = classify(e, p, 6, good)
        histogram = Counter(sum(w[j] == w[axes[0]] for j in range(6)) for w in bad if w[axes[0]] == w[axes[1]])
        check(state == "open" and min(histogram) == 3, "two-sleeve root bound")
    for colors in itertools.product((1, 2, 3), repeat=3):
        check((colors[0] ^ colors[1] ^ colors[2] == 0) == (len(set(colors)) == 3), "nonzero vertex")
    check((2 ^ 2 ^ 0) == 0 and len({2, 0}) != 3, "zero-domain boundary")

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    reference()
    for d, total, nprofiles in ((3, 2, 2), (4, 24, 9), (5, 1344, 44)):
        count, words = tight_block_demo(d)
        check((count, len(words)) == (total, nprofiles) and all(len(set(w)) == d for w in words), "tight block")
    killed = mutation_checks()
    print("rank/nonzero + sleeve + Kempe + lift checks; mutations:", killed)
    if "--one-lifts" in sys.argv:
        check_one()
    if "--full" in sys.argv:
        c1 = tuple(c1_gate(inside, z) for inside in (False, True) for z in range(1, 5))
        check(c1 == C1, "degree-two column census")
        print("c1 gate", c1)
        for r in (1, 2, 3, 4):
            data = census(r)
            check(token(data) == FULL[r], "full census " + str(r))
            print(r, data)
    print("PASS (no full-layer assertion)")

if __name__ == "__main__":
    main()
