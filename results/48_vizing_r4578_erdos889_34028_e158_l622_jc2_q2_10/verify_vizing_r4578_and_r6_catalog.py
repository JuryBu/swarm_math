"""Standalone verification of finite certificates (not a proof of the proposed +34 bound)."""
import ast
import sys
from collections import Counter
from functools import lru_cache, reduce
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from math import comb,factorial
def bits(m):
    ones=0
    while m:
        ones+=1;m &= m-1
    return ones
def push(p,m):
    return sum(1<<p[i] for i in range(len(p)) if m&(1<<i))
def perm_cycles(p):
    seen=set();cycles=[]
    for i in range(len(p)):
        if i in seen:continue
        seq=[];u=i
        while u not in seen:
            seq.append(u);seen.add(u);u=p[u]
        cycles.append(tuple(seq))
    return tuple(cycles)
def tree_stamp(E,v,par):
    kids=[]
    for z,m in E:
        if not m>>v&1:continue
        u=(m^(1<<v)).bit_length()-1
        if u!=par:kids.append(str(z)+tree_stamp(E,u,v))
    return "("+''.join(sorted(kids))+")"
def forest_key(r,E):
    cc=[1<<i for i in range(r)]
    for _,m in E:
        hits=[a for a in cc if a&m]
        if len(hits)!=2:return None
        cc=[a for a in cc if not a&m]+[hits[0]|hits[1]]
    return tuple(sorted(min(tree_stamp(E,i,-1) for i in range(r) if m>>i&1) for m in cc))
def forests_colored(r):
    layer=[()]
    for j in range(r):
        if r-1-j<=4:
            for edges in layer:
                if sum(z for z,_ in edges)<=4-(r-1-j):yield edges
        if j==r-1:break
        new={}
        for edges in layer:
            deg=[sum(m>>i&1 for _,m in edges) for i in range(r)]
            for a,b in combinations(range(r),2):
                if max(deg[a],deg[b])>=3:continue
                for z in (0,1):
                    if sum(t for t,_ in edges)+z>4:continue
                    e=edges+((z,1<<a|1<<b),);name=forest_key(r,e)
                    if name is not None and name not in new:new[name]=e
        layer=list(new.values())
def forest_aut(r,E):
    deg=[tuple(sorted(z for z,m in E if m>>i&1)) for i in range(r)]
    blocks=[tuple(i for i in range(r) if deg[i]==v) for v in sorted(set(deg))]
    target=set(E);out=[]
    for vv in product(*(permutations(b) for b in blocks)):
        p=list(range(r))
        for old,new in zip(blocks,vv):
            for i,j in zip(old,new):p[i]=j
        if {(z,push(p,m)) for z,m in E}==target:out.append(tuple(p))
    return out
def col_hall(ms):
    union=[0]
    for m in ms:union.extend([v|m for v in union])
    return all(bits(s)>bits(i) for i,s in enumerate(union) if i)
def decorated(r,E):
    aut=forest_aut(r,E);ntri=r-1-len(E)
    if not ntri:
        yield (),aut;return
    coords=[m for m in range(1<<r) if bits(m)==3];index={m:i for i,m in enumerate(coords)}
    maps=[tuple(index[push(p,m)] for m in coords) for p in aut]
    binm=tuple(m for z,m in E);rem=[3-sum(m>>i&1 for m in binm) for i in range(r)]
    layer={()}
    for height in range(ntri):
        new=set()
        for prev in layer:
            rn=[rem[i]-sum(coords[j]>>i&1 for j in prev) for i in range(r)]
            for j in range(prev[-1] if prev else 0,len(coords)):
                m=coords[j]
                if any(not rn[i] and m>>i&1 for i in range(r)):continue
                sub=prev+(j,)
                if any(tuple(sorted(h[u] for u in sub))<sub for h in maps):continue
                if not col_hall(binm+tuple(coords[u] for u in sub)):continue
                new.add(sub)
        layer=new
    for sub in sorted(layer):
        yield tuple(coords[j] for j in sub),tuple(p for p,h in zip(aut,maps) if tuple(sorted(h[u] for u in sub))==sub)
def rowperm(profile):
    p=[];rem=[]
    for period,q in profile:
        at=len(p);p.extend(list(range(at+1,at+period))+[at]);rem.extend([q]*period)
    return tuple(p),tuple(rem)
@lru_cache(16)
def endtypes(pat):
    typ=tuple(v for x in pat for v in ((0,0),(0,1),(1,1))[x])
    group=[p for p in permutations(range(6)) if all(p[i^1]==(p[i]^1) and typ[i]==typ[p[i]] for i in range(6))]
    cells={}
    for p in group:
        key=[]
        for cyc in perm_cycles(tuple(p[2*i]//2 for i in range(3))):
            v=2*cyc[0]
            for _ in cyc:v=p[v]
            key.append((pat[cyc[0]],len(cyc),v%2))
        name=tuple(sorted(key))
        _,count=cells.get(name,(p,0));cells[name]=(p,count+1)
    return typ,tuple(cells.values())
@lru_cache(35000)
def fixed_cols(profile,pat,s):
    p,rem=rowperm(profile);r=len(p);typ,_=endtypes(pat)
    caps=tuple(1+v for v in typ);masks=[m for m in range(1<<r) if bits(m)<=2]
    tr={m:push(p,m) for m in masks}
    # 4-bit coordinates; all live sums <=6. Invalid over-cap coords set the test bit 8.
    unit=sum(1<<(4*i) for i in range(r));target=sum(v<<(4*i) for i,v in enumerate(rem))
    block=7*unit-target;guard=8*unit;pack={m:sum(1<<(4*i) for i in range(r) if m>>i&1) for m in masks}
    bundles=[]
    for cyc in perm_cycles(tuple(s[2*i]//2 for i in range(3))):
        v=2*cyc[0];w=v^1;poss=Counter()
        for a in masks:
            if bits(a)>caps[v]:continue
            for b in masks:
                if a&b or bits(b)>caps[w]:continue
                x,y=a,b;pos=v;key=0
                for _ in cyc:key+=pack[x]+pack[y];x=tr[x];y=tr[y];pos=s[pos]
                end=(x,y) if pos==v else (y,x)
                if end==(a,b) and not (key+block)&guard:poss[key]+=1
        bundles.append(poss)
    bundles.sort(key=len)
    if len(bundles)==1:return bundles[0][target]
    if len(bundles)==2:return sum(v*bundles[1][target-k] for k,v in bundles[0].items())
    acc=0
    for k,v in bundles[0].items():
        for h,w in bundles[1].items():
            if not (k+h+block)&guard:acc+=v*w*bundles[2][target-k-h]
    return acc
def sleeves(n,ban):
    out=[]
    for m in range(n//2+1):
        count=0
        for j in range(min(ban,m)+1):
            q=m-j;term=comb(n-2*j,2*q)*factorial(2*q)//(2**q*factorial(q))
            count+=(-1 if j%2 else 1)*comb(ban,j)*term
        out.append(count)
    return tuple(out)
def verify_row(r):
    result=Counter()
    for E in forests_colored(r):
        for tri,aut in decorated(r,E):
            ky=sum(t for t,m in E)+len(tri);Y=tuple(m for t,m in E)+tri
            rem=tuple(3-sum(m>>i&1 for m in Y) for i in range(r))
            if min(rem)<0:continue
            fullcut=any(bits(s)==len(gr)+1 for j in range(1,len(tri)+1) for gr in combinations(tri,j) for s in [reduce(int.__or__,gr,0)])
            hist=Counter(tuple(sorted((len(c),rem[c[0]]) for c in perm_cycles(a))) for a in aut)
            for pat in combinations_with_replacement(range(3),3):
                k=ky+sum(pat)
                if k>4 or r>4+k or sum(rem)>6+sum(pat):continue
                _,ends=endtypes(pat);den=len(aut)*sum(m for _,m in ends)
                fixed=sum(n*m*fixed_cols(h,pat,s) for h,n in hist.items() for s,m in ends)
                if fixed%den:raise CheckError("non-integral Burnside mean")
                num=fixed//den;result['bases']+=num
                for m,ways in enumerate(sleeves(5+r-k,pat.count(0))):
                    case="ternary-cut" if fullcut else "one-cut" if 9-2*m==1 else "ordinary-five" if r>=7 and k==4 and m>=2 else "unscanned"
                    result[case]+=num*ways
    return tuple(result[k] for k in ("bases","ternary-cut","one-cut","ordinary-five","unscanned"))
def skeleton(r,x,y,pairs):
    """Named ports: direct first, then single low sleeves. Rows 0..r-1."""
    cols=x+y;t=r+len(cols)
    E=[(r+i,r+i+1) for i in range(0,len(x),2)]
    dirs=[];ordinary=[]
    for j,(typ,mask) in enumerate(cols):
        E.extend((u,r+j) for u in range(r) if mask>>u&1)
        if typ==0:ordinary.append(r+j)
        nd=3-int(typ==1)-int(typ==0)-int(j<len(x))-bin(mask).count("1")
        dirs.extend([r+j]*nd)
    d=len(dirs);shared=set()
    for i,j in pairs:
        E.extend(((ordinary[i],t),(ordinary[j],t)));shared.update((i,j));t+=1
    for i,v in enumerate(ordinary):
        if i not in shared:
            E.append((v,t));dirs.append(t);t+=1
    return tuple(E),tuple(dirs),d

def extend(E,P,w):
    size=1+max([-1]+[u for uv in E for u in uv]+list(P))
    flags=[0]*size
    for u,c in zip(P,w):
        if flags[u]&(1<<c):return False
        flags[u]|=1<<c
    pending=[(E,flags)]
    while pending:
        edges,state=pending.pop()
        if not edges:return True
        options=[7&~(state[u]|state[v]) for u,v in edges]
        key=min(range(len(edges)),key=lambda j:bin(options[j]).count("1"))
        u,v=edges[key];rest=edges[:key]+edges[key+1:]
        for b in (1,2,4):
            if options[key]&b:
                nxt=state[:];nxt[u]|=b;nxt[v]|=b;pending.append((rest,nxt))
    return False

def low_check(case):
    key, x, y, pairs, ops, shore = case
    r = key[0]
    E, P, d = skeleton(r, x, y, pairs)
    low = sum(t == 0 for t, m in x + y) - len(pairs)
    if low > 7 or not ops or len(ops) > 2:
        return False
    if len(ops) > 1 and any(f != 3 for f, S, args in ops):
        return False
    for family, seq, args in ops:
        size = 1 + max([v for e in E for v in e] + list(P))
        S = frozenset(seq)
        if len(S) < 3 or len(S) != len(seq) or not S <= set(range(size)):
            return False
        G = tuple((u, v) for u, v in E if u in S and v in S)
        reach = {min(S)}
        for _ in S:
            for u, v in G:
                if u in reach or v in reach:
                    reach.update((u, v))
        if reach != S:
            return False
        expanded = E + tuple((p, size) for p in P)
        C = [(u, v, j) if u in S else (v, u, j)
             for j, (u, v) in enumerate(expanded) if (u in S) != (v in S)]
        C0 = tuple(v for v, u, j in C)
        if len(C) != abs(family):
            return False
        Q = list(P)
        H = [(u, v) for u, v in E if u not in S and v not in S]
        R = set(range(size)) - S
        if family == -3:
            drop = args[0]
            if drop not in (0, 1, 2):
                return False
            a, b = (j for j in range(3) if j != drop)
            words = [tuple(c if j == drop else 0 for j in range(3)) for c in (0, 1)]
            _, va, ja = C[a]
            _, vb, jb = C[b]
            _, vd, jd = C[drop]
            if va == vb:
                return False
            if va == size:
                Q[ja - len(E)] = vb
            elif vb == size:
                Q[jb - len(E)] = va
            else:
                H.append((va, vb))
            if vd == size:
                i = jd - len(E)
                d -= int(i < d)
                del Q[i]
        else:
            if family == 2:
                words = [(0, 1)]
                names = (size, size)
                R.add(size)
            elif family == 3:
                words = [(0, 1, 2)]
                names = (min(S),) * 3
                R.add(min(S))
            elif family == 4:
                if len(args) != 4 or args.count(0) != 2 or args.count(1) != 2:
                    return False
                a, b = (j for j in range(4) if args[j] == 0)
                c, f = (j for j in range(4) if args[j] == 1)
                words = []
                for i in (0, 1):
                    t = [0] * 4
                    t[b] = 1
                    t[c], t[f] = i, 1 - i
                    words.append(tuple(t))
                names = tuple(size + i for i in args)
                R.update(names)
                H.append((size, size + 1))
            else:
                return False
            for k, (_, v, j) in enumerate(C):
                if v == size:
                    Q[j - len(E)] = names[k]
                else:
                    H.append((v, names[k]))
        if not all(extend(G, C0, w) for w in words):
            return False
        index = {v: i for i, v in enumerate(sorted(R))}
        E = tuple((index[u], index[v]) for u, v in H)
        P = tuple(index[v] for v in Q)
    size = 1 + max([v for e in E for v in e] + list(P))
    if len(shore) != size or any(i not in (0, 1) for i in shore):
        return False
    flaws = [0, 0]
    for u, v in E:
        if shore[u] == shore[v]:
            flaws[shore[u]] += 1
    for i, u in enumerate(P):
        if shore[u] == int(i >= d):
            flaws[shore[u]] += 1
    return max(flaws) <= 1
def check_cut(r,x,y):
    # All columns and rows in a witness have degree THREE in the true graph; no I2 is part of it.
    ms=tuple(m for _,m in x+y)
    for mask in range(1,1<<r):
        if bits(mask)<2:continue
        row_vertices=tuple(i for i in range(r) if mask>>i&1)
        candidates=set(row_vertices)
        for j in range(6,len(ms)):
            if bits(ms[j]&mask)>=2:candidates.add(r+j)
        for j in range(0,6,2):
            a=bits(ms[j]&mask);b=bits(ms[j+1]&mask)
            cost,uu,vv=min((3*(u+v)-2*(a*u+b*v+u*v),u,v) for u,v in product((0,1),repeat=2))
            if uu:candidates.add(r+j)
            if vv:candidates.add(r+j+1)
        E=tuple((i,r+j) for j,m in enumerate(ms) for i in row_vertices if m>>i&1)
        E+=tuple((r+j,r+j+1) for j in (0,2,4))
        internal=sum(u in candidates and v in candidates for u,v in E)
        if 3*len(candidates)-2*internal<=3:return True
    return False

def partitions(active,w,d):
    if not active:
        yield ();return
    i=active[0];others=active[1:]
    for p in partitions(others,w,d):yield ((i,),)+p
    for j in others:
        if ((i<d)==(j<d))!=(w[i]!=w[j]):continue
        for p in partitions(tuple(k for k in others if k!=j),w,d):yield ((i,j),)+p

def survives(w,B,d):
    for a,b in ((0,1),(1,2),(0,2)):
        active=tuple(i for i,c in enumerate(w) if c==a or c==b)
        for p in partitions(active,w,d):
            orbit={w}
            for block in p:
                orbit|={tuple(a+b-c if i in block else c for i,c in enumerate(z)) for z in orbit}
                if not orbit<=B:break
            else:break
        else:return False
    return True

def fixed_table(E,P,d):
    B={w for w in product(range(3),repeat=len(P)) if not extend(E,P,w)}
    raw=len(B)
    while B:
        new={w for w in B if survives(w,B,d)}
        if len(new)==len(B):break
        B=new
    return raw,B

def late_check(case):
    key, x, y, ports, family, seq, args, shore = case
    r = key[0]
    E, P, d = skeleton(r, x, y, ports)
    if family == "cut-critical":
        j = args[0]
        if not 0 <= j < len(P):
            return False
        raw, F = fixed_table(E, P, d)
        return bool(F) and not any(extend(E, P, w[:j] + (c,) + w[j+1:]) for w in F for c in range(3))
    N = 1 + max([u for e in E for u in e] + list(P))
    S = frozenset(seq)
    if len(S) < 3 or len(S) != len(seq) or not S <= set(range(N)):
        return False
    G = tuple((u, v) for u, v in E if u in S and v in S)
    reach = {min(S)}
    for _ in S:
        for u, v in G:
            if u in reach or v in reach:
                reach.update((u, v))
    if reach != S:
        return False
    ext = E + tuple((u, N) for u in P)
    cut = [(u, v, j) if u in S else (v, u, j)
           for j, (u, v) in enumerate(ext) if (u in S) != (v in S)]
    Q = tuple(u for u, v, j in cut)
    if family in ("neq-reduce","eq-reduce"):
        if len(cut) != 2:return False
        neq = family == "neq-reduce"
        if extend(G,Q,(0,1)) != neq or extend(G,Q,(0,0)) == neq:
            return False
        T = set(range(r,r+len(x+y)))
        q = len(S) - 2*len(S&T)
        nt = sum((v in T) if j < len(E) else (j-len(E) >= d) for _,v,j in cut)
        return q <= ((1 if nt == 2 else -1) if neq else (-2 if nt == 0 else 0))
    if family != "pair-free" or len(cut) not in (4,5) or len(args)!=2:
        return False
    j0,j1 = args
    use = set(j0+j1)
    if len(use)!=4 or not use <= set(range(len(cut))):
        return False
    for w in product(range(3),repeat=len(cut)):
        if w[j0[0]]==w[j0[1]] or w[j1[0]]==w[j1[1]]:
            continue
        if not extend(G,Q,w):
            return False
    H = [(u,v) for u,v in E if u not in S and v not in S]
    P1 = list(P); new = {}
    for k,pair in enumerate(args):
        for j in pair:
            new[j] = N+k
    drops = []
    for i,(_,v,j) in enumerate(cut):
        if i in new:
            if v==N:P1[j-len(E)]=new[i]
            else:H.append((v,new[i]))
        elif v==N:
            drops.append(j-len(E))
    for j in sorted(drops,reverse=True):
        d-=int(j<d);del P1[j]
    index={v:i for i,v in enumerate(sorted((set(range(N))-S)|set(new.values())))}
    if len(shore)!=len(index) or any(s not in (0,1) for s in shore):
        return False
    flaws = [0,0]
    for u,v in H:
        if shore[index[u]]==shore[index[v]]:
            flaws[shore[index[u]]]+=1
    for j,v in enumerate(P1):
        if shore[index[v]]==int(j>=d):
            flaws[shore[index[v]]]+=1
    if max(flaws) > 1:return False
    return True

def five_check(case):
    key,x,y,ports=case
    r=key[0]
    E,P,d=skeleton(r,x,y,ports)
    if len(P)!=5 or d not in (4,5):
        return False
    if 9-sum(typ==0 for typ,mask in x+y)+len(ports)<2:
        return False
    _,F=fixed_table(E,P,d)
    deg=[0]*5
    count=0
    for i,j in combinations(range(d),2):
        if d==4:
            triple=(i,j,4)
            other=tuple(k for k in range(4) if k not in (i,j))
            block=not any(len({w[k] for k in triple})==3 and w[other[0]]!=w[other[1]] for w in F)
            count+=int(block)
        else:
            other=tuple(k for k in range(5) if k not in (i,j))
            block=not any(w[i]==w[j] and len({w[k] for k in other})==3 for w in F)
            deg[i]+=int(block);deg[j]+=int(block)
    if d==4:
        return count >= 2
    return max(deg)>=3

def seven_check(case):
    key,x,y,pairs,A,B,witness=case
    r=key[0]
    E,P,d=skeleton(r,x,y,pairs)
    if len(P)!=7 or d!=5:
        return False
    if len(A)!=3 or len(B)!=3 or len(set(A+B))!=6:
        return False
    if any(not (0<=u<v<d<=t<7) for u,v,t in (A,B)):
        return False
    if 9-sum(typ==0 for typ,mask in x+y)+len(pairs)<3:
        return False
    F={w for w in product(range(3),repeat=7) if not extend(E,P,w)}
    while F:
        nextF=set()
        for w in F:
            alive=True
            for i in range(7):
                if not alive:break
                old=w[i]
                for new in range(3):
                    if new==old:continue
                    v=list(w);v[i]=new
                    if tuple(v) in F:continue
                    pair=False
                    for j in range(7):
                        if j==i or w[j] not in (old,new):continue
                        if ((i<d)==(j<d)) == (old==w[j]):continue
                        v[j]=old+new-w[j]
                        if tuple(v) in F:
                            pair=True;break
                        v[j]=w[j]
                    if not pair:
                        alive=False;break
            if alive:nextF.add(w)
        if nextF==F:break
        F=nextF
    for tri in (A,B):
        if any(len({w[j] for j in tri})==3 for w in F):
            return False
    if len(witness)!=7 or any(t not in (0,1,2) for t in witness):
        return False
    spare=[]
    for u,v,t in (A,B):
        if witness[u]==witness[v] or witness[t] not in (witness[u],witness[v]):
            return False
        spare.append(witness[u]+witness[v]-witness[t])
    unused=next(j for j in range(7) if j not in A+B)
    if spare[0]==spare[1]==witness[unused]:
        return False
    return witness not in F

def physical_crown(r,x,y,p):
    E,P,d=skeleton(r,x,y,p)
    if d or len(P) not in (7,9):raise CheckError("three-star sample scope")
    tail=3 if len(P)==9 else 2
    rejected=[]
    for w2 in permutations(range(3),tail):
        for w3 in permutations(range(3),tail):
            w=(0,1,2)+w2+w3
            if not extend(E,P,w):rejected.append(w)
    return tuple(rejected)

# === END PRODUCTION CORE ===
class CheckError(RuntimeError):
    pass

def need(flag,reason):
    if not flag:raise CheckError(reason)
LOW_viz_r4578 = [((3, 129, 15),
  ((0, 0), (0, 1), (0, 0), (0, 2), (0, 0), (2, 4)),
  ((2, 7), (2, 7)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 9, 10), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 1, 0, 0)),
 ((3, 130, 15),
  ((0, 0), (0, 1), (0, 0), (0, 2), (0, 4), (2, 0)),
  ((2, 7), (2, 7)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 9, 10), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 0, 1, 0)),
 ((3, 131, 6),
  ((0, 0), (0, 1), (0, 0), (0, 2), (2, 0), (2, 4)),
  ((2, 7), (2, 7)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 9, 10), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 1, 0)),
 ((3, 360, 51),
  ((0, 0), (0, 4), (0, 0), (0, 4), (0, 0), (2, 3)),
  ((0, 3), (2, 7)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (0, 1, 8, 9, 10), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 1)),
 ((3, 361, 15),
  ((0, 0), (0, 4), (0, 0), (0, 4), (0, 0), (2, 3)),
  ((2, 3), (2, 7)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 8, 9, 10), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 0)),
 ((3, 364, 51),
  ((0, 0), (0, 4), (0, 0), (0, 4), (0, 1), (2, 2)),
  ((0, 3), (2, 7)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (2, 3, 4, 5, 6, 11, 12), ()),),
  (1, 1, 1, 0, 1, 0, 0, 1)),
 ((3, 366, 15),
  ((0, 0), (0, 4), (0, 0), (0, 4), (2, 0), (2, 3)),
  ((0, 3), (2, 7)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 8, 9, 10), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 0)),
 ((3, 367, 6),
  ((0, 0), (0, 4), (0, 0), (0, 4), (2, 0), (2, 3)),
  ((2, 3), (2, 7)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 8, 9, 10), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1)),
 ((3, 392, 20),
  ((0, 0), (0, 4), (0, 0), (2, 3), (0, 0), (2, 4)),
  ((0, 3), (2, 7)),
  ((0, 4), (1, 2)),
  ((3, (0, 1, 6, 9, 10), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 1, 0, 0)),
 ((3, 397, 20),
  ((0, 0), (0, 4), (0, 0), (2, 3), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((0, 4), (1, 2)),
  ((3, (0, 1, 6, 9, 10), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 0, 1, 0)),
 ((3, 400, 7),
  ((0, 0), (0, 4), (0, 0), (2, 3), (2, 0), (2, 4)),
  ((0, 3), (2, 7)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 6, 9, 10), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 1, 0)),
 ((3, 544, 57),
  ((0, 0), (2, 1), (0, 2), (0, 4), (0, 2), (0, 4)),
  ((0, 3), (2, 5)),
  ((0, 5), (1, 4), (2, 3)),
  ((3, (0, 1, 2, 5, 6, 7, 8, 9, 10, 12, 13), ()),),
  (1, 1, 0, 0)),
 ((3, 545, 10),
  ((0, 0), (2, 1), (0, 2), (0, 4), (0, 2), (0, 4)),
  ((2, 3), (2, 5)),
  ((1, 4), (2, 3)),
  ((3, (0, 1, 2, 5, 6, 7, 8, 9, 10, 11, 12), ()),),
  (1, 1, 0, 0)),
 ((3, 781, 57),
  ((0, 1), (2, 0), (0, 2), (0, 4), (0, 2), (0, 4)),
  ((0, 3), (2, 5)),
  ((0, 5), (1, 4), (2, 3)),
  ((3, (0, 1, 2, 5, 6, 7, 8, 9, 10, 12, 13), ()),),
  (1, 0, 1, 0)),
 ((3, 782, 10),
  ((0, 1), (2, 0), (0, 2), (0, 4), (0, 2), (0, 4)),
  ((2, 3), (2, 5)),
  ((1, 4), (2, 3)),
  ((3, (0, 1, 2, 5, 6, 7, 8, 9, 10, 11, 12), ()),),
  (1, 0, 1, 0)),
 ((3, 825, 15),
  ((0, 2), (0, 4), (0, 2), (0, 4), (2, 0), (2, 1)),
  ((0, 3), (2, 5)),
  ((0, 3), (1, 2)),
  ((3, (2, 3, 4, 5, 6, 11, 12), ()), (3, (0, 1, 2, 5, 6), ())),
  (1, 1, 0, 0)),
 ((3, 826, 6),
  ((0, 2), (0, 4), (0, 2), (0, 4), (2, 0), (2, 1)),
  ((2, 3), (2, 5)),
  ((0, 3), (1, 2)),
  ((3, (2, 3, 4, 5, 6, 11, 12), ()), (3, (0, 1, 2, 5, 6), ())),
  (1, 1, 0)),
 ((4, 928, 51),
  ((0, 0), (0, 2), (0, 0), (0, 2), (0, 0), (2, 12)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (0, 2, 3, 9, 10, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 1)),
 ((4, 929, 15),
  ((0, 0), (0, 2), (0, 0), (0, 2), (0, 0), (2, 12)),
  ((2, 3), (2, 13), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 2, 3, 9, 10, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 0)),
 ((4, 930, 51),
  ((0, 0), (0, 2), (0, 0), (0, 2), (0, 1), (2, 12)),
  ((0, 3), (2, 12), (2, 13)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (2, 3, 9, 11, 12), ()), (3, (1, 3, 4, 5, 6, 9, 10), ())),
  (1, 1, 1, 0, 0, 1)),
 ((4, 933, 51),
  ((0, 0), (0, 2), (0, 0), (0, 2), (0, 4), (2, 8)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (0, 2, 3, 11, 12), ()), (3, (1, 2, 3, 4, 5, 9, 10), ())),
  (1, 1, 0, 1, 0, 1)),
 ((4, 934, 15),
  ((0, 0), (0, 2), (0, 0), (0, 2), (0, 4), (2, 8)),
  ((2, 3), (2, 13), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 2, 3, 8, 9, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 936, 15),
  ((0, 0), (0, 2), (0, 0), (0, 2), (2, 0), (2, 12)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 2, 3, 9, 10, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 0)),
 ((4, 937, 15),
  ((0, 0), (0, 2), (0, 0), (0, 2), (2, 1), (2, 12)),
  ((0, 3), (2, 12), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 2, 3, 8, 9, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 938, 15),
  ((0, 0), (0, 2), (0, 0), (0, 2), (2, 4), (2, 8)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 2, 3, 8, 9, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 939, 15),
  ((0, 0), (0, 2), (0, 0), (0, 2), (2, 4), (2, 9)),
  ((0, 3), (2, 12), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 2, 3, 8, 9, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 941, 15),
  ((0, 0), (0, 2), (0, 0), (0, 4), (0, 0), (2, 8)),
  ((2, 7), (2, 11), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 3, 10, 11, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 950, 15),
  ((0, 0), (0, 2), (0, 0), (0, 4), (0, 8), (2, 0)),
  ((2, 7), (2, 11), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 3, 10, 11, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 0, 1, 0)),
 ((4, 1001, 21),
  ((0, 0), (0, 2), (0, 0), (2, 2), (0, 0), (2, 12)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 4), (1, 3)),
  ((3, (0, 2, 3, 9, 10, 11, 12), ()), (3, (0, 1, 2, 3, 6, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 1002, 21),
  ((0, 0), (0, 2), (0, 0), (2, 2), (0, 1), (2, 12)),
  ((0, 3), (2, 12), (2, 13)),
  ((0, 4), (1, 3)),
  ((3, (2, 3, 9, 11, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8, 9, 10), ())),
  (1, 1, 0, 0)),
 ((4, 1005, 21),
  ((0, 0), (0, 2), (0, 0), (2, 2), (0, 4), (2, 8)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 4), (1, 3)),
  ((3, (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14), ()),),
  (1, 1, 0, 0)),
 ((4, 1006, 21),
  ((0, 0), (0, 2), (0, 0), (2, 2), (0, 4), (2, 9)),
  ((0, 3), (2, 12), (2, 13)),
  ((0, 4), (1, 3)),
  ((3, (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14), ()),),
  (1, 1, 0, 0)),
 ((4, 1092, 20),
  ((0, 0), (0, 2), (0, 0), (2, 12), (0, 2), (2, 0)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 4), (1, 2)),
  ((3, (0, 2, 3, 7, 10, 11, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 0, 1, 0)),
 ((4, 1204, 20),
  ((0, 0), (0, 2), (0, 1), (2, 12), (0, 2), (2, 0)),
  ((0, 3), (2, 12), (2, 13)),
  ((0, 4), (1, 2)),
  ((3, (2, 3, 7, 11, 12), ()), (3, (0, 1, 2, 3, 4, 5, 8, 9, 10), ())),
  (1, 0, 1, 0)),
 ((4, 1242, 21),
  ((0, 0), (0, 2), (0, 2), (2, 0), (0, 4), (2, 8)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 4), (1, 3)),
  ((3, (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14), ()),),
  (1, 0, 1, 0)),
 ((4, 1243, 21),
  ((0, 0), (0, 2), (0, 2), (2, 0), (0, 4), (2, 9)),
  ((0, 3), (2, 12), (2, 13)),
  ((0, 4), (1, 3)),
  ((3, (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14), ()),),
  (1, 0, 1, 0)),
 ((4, 1457, 15),
  ((0, 0), (0, 4), (0, 0), (0, 8), (0, 0), (2, 8)),
  ((2, 7), (2, 7), (2, 11)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 5, 10, 11, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 1485, 15),
  ((0, 0), (0, 4), (0, 0), (0, 8), (0, 8), (2, 0)),
  ((2, 7), (2, 7), (2, 11)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 5, 10, 11, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 0, 1, 0)),
 ((4, 2067, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 0), (2, 4)),
  ((2, 7), (2, 7), (2, 11)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 9, 10, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 0)),
 ((4, 2068, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 0), (2, 6)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (0, 1, 2, 9, 10, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 1)),
 ((4, 2069, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 0), (2, 6)),
  ((2, 3), (2, 7), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 9, 10, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 0)),
 ((4, 2078, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 2), (2, 4)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (3, 4, 5, 6, 7, 13, 14), ()),),
  (1, 1, 1, 1, 0, 1, 0, 0, 0, 1)),
 ((4, 2083, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 4), (2, 0)),
  ((2, 7), (2, 7), (2, 11)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 8, 10, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 0)),
 ((4, 2084, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 4), (2, 2)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (3, 4, 5, 6, 7, 13, 14), ()),),
  (1, 1, 1, 1, 0, 1, 0, 0, 0, 1)),
 ((4, 2089, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 4), (2, 3)),
  ((2, 3), (2, 7), (2, 12)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 8, 9, 10, 11), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 2090, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 0), (2, 6)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 9, 10, 11, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (0, 1, 1, 0)),
 ((4, 2091, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 1), (2, 6)),
  ((0, 3), (0, 5), (2, 14)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (3, 4, 5, 6, 7, 13, 14), ()),),
  (1, 1, 1, 1, 1, 0, 0, 0, 0, 1)),
 ((4, 2092, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 1), (2, 6)),
  ((0, 3), (0, 12), (2, 7)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (0, 1, 2, 8, 9, 10, 12), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (1, 1, 0, 1)),
 ((4, 2094, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 1), (2, 6)),
  ((0, 3), (2, 7), (2, 12)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 8, 9, 10, 11), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 2096, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 2), (2, 5)),
  ((0, 3), (0, 5), (2, 14)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (3, 4, 5, 6, 7, 13, 14), ()),),
  (1, 1, 1, 1, 1, 0, 0, 0, 0, 1)),
 ((4, 2098, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 3), (2, 4)),
  ((0, 3), (0, 12), (2, 7)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (0, 1, 8, 10, 12), ()), (3, (2, 3, 4, 5, 6, 9, 10), ())),
  (0, 1, 1, 1, 0, 1)),
 ((4, 2100, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 3), (2, 4)),
  ((0, 3), (2, 7), (2, 12)),
  ((0, 3), (1, 2)),
  ((3, (0, 1, 2, 8, 9, 10, 11), ()), (3, (1, 2, 3, 4, 5, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 2214, 20),
  ((0, 0), (0, 8), (0, 0), (2, 6), (0, 0), (2, 8)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 4), (1, 2)),
  ((3, (0, 1, 2, 7, 10, 11, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 2237, 20),
  ((0, 0), (0, 8), (0, 0), (2, 6), (0, 8), (2, 0)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 4), (1, 2)),
  ((3, (0, 1, 2, 7, 10, 11, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8), ())),
  (1, 0, 1, 0)),
 ((4, 2269, 21),
  ((0, 0), (0, 8), (0, 0), (2, 8), (2, 1), (2, 6)),
  ((0, 3), (0, 12), (2, 7)),
  ((0, 4), (1, 3)),
  ((3, (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14), ()),),
  (1, 1, 0, 0)),
 ((4, 2271, 21),
  ((0, 0), (0, 8), (0, 0), (2, 8), (2, 3), (2, 4)),
  ((0, 3), (0, 12), (2, 7)),
  ((0, 4), (1, 3)),
  ((3, (0, 1, 8, 10, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8, 9, 10), ())),
  (1, 1, 0, 0)),
 ((4, 2726, 21),
  ((0, 0), (0, 8), (0, 8), (2, 0), (2, 1), (2, 6)),
  ((0, 3), (0, 12), (2, 7)),
  ((0, 4), (1, 3)),
  ((3, (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14), ()),),
  (1, 0, 1, 0)),
 ((4, 2728, 21),
  ((0, 0), (0, 8), (0, 8), (2, 0), (2, 3), (2, 4)),
  ((0, 3), (0, 12), (2, 7)),
  ((0, 4), (1, 3)),
  ((3, (0, 1, 8, 10, 12), ()), (3, (0, 1, 2, 3, 4, 7, 8, 9, 10), ())),
  (1, 0, 1, 0)),
 ((4, 3176, 57),
  ((0, 0), (2, 2), (0, 4), (0, 8), (0, 4), (0, 8)),
  ((0, 3), (2, 5), (2, 11)),
  ((0, 5), (1, 4), (2, 3)),
  ((3, (0, 1, 2, 3, 6, 7, 8, 9, 10, 11, 12, 14, 15), ()),),
  (1, 1, 0, 0)),
 ((4, 3177, 10),
  ((0, 0), (2, 2), (0, 4), (0, 8), (0, 4), (0, 8)),
  ((2, 3), (2, 5), (2, 11)),
  ((1, 4), (2, 3)),
  ((3, (0, 1, 2, 3, 6, 7, 8, 9, 10, 11, 12, 13, 14), ()),),
  (1, 1, 0, 0)),
 ((4, 3441, 57),
  ((0, 0), (2, 4), (0, 2), (0, 8), (0, 2), (0, 8)),
  ((0, 3), (2, 5), (2, 13)),
  ((0, 5), (1, 4), (2, 3)),
  ((3, (0, 1, 2, 3, 6, 7, 8, 9, 10, 11, 12, 14, 15), ()),),
  (1, 1, 0, 0)),
 ((4, 4932, 57),
  ((0, 1), (2, 4), (0, 2), (0, 8), (0, 2), (0, 8)),
  ((0, 3), (2, 5), (2, 12)),
  ((0, 5), (1, 4), (2, 3)),
  ((3, (3, 6, 7, 8, 9, 14, 15), ()),),
  (1, 1, 0, 0, 0, 1, 0, 1, 1, 1)),
 ((4, 5243, 51),
  ((0, 2), (0, 8), (0, 2), (0, 8), (0, 4), (2, 0)),
  ((0, 3), (2, 5), (2, 13)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (3, 4, 5, 6, 7, 13, 14), ()), (3, (0, 1, 2, 3, 6, 7, 8), ())),
  (1, 0, 1, 0)),
 ((4, 5245, 15),
  ((0, 2), (0, 8), (0, 2), (0, 8), (2, 0), (2, 4)),
  ((0, 3), (2, 5), (2, 13)),
  ((0, 3), (1, 2)),
  ((3, (3, 4, 5, 6, 7, 13, 14), ()), (3, (0, 1, 2, 3, 6, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 5375, 57),
  ((0, 2), (2, 0), (0, 4), (0, 8), (0, 4), (0, 8)),
  ((0, 3), (2, 5), (2, 11)),
  ((0, 5), (1, 4), (2, 3)),
  ((3, (0, 1, 2, 3, 6, 7, 8, 9, 10, 11, 12, 14, 15), ()),),
  (1, 0, 1, 0)),
 ((4, 5376, 10),
  ((0, 2), (2, 0), (0, 4), (0, 8), (0, 4), (0, 8)),
  ((2, 3), (2, 5), (2, 11)),
  ((1, 4), (2, 3)),
  ((3, (0, 1, 2, 3, 6, 7, 8, 9, 10, 11, 12, 13, 14), ()),),
  (1, 0, 1, 0)),
 ((4, 5496, 15),
  ((0, 4), (0, 8), (0, 4), (0, 8), (2, 0), (2, 2)),
  ((0, 3), (2, 5), (2, 11)),
  ((0, 3), (1, 2)),
  ((3, (3, 4, 5, 6, 7, 13, 14), ()), (3, (0, 1, 2, 3, 6, 7, 8), ())),
  (1, 1, 0, 0)),
 ((4, 5498, 51),
  ((0, 4), (0, 8), (0, 4), (0, 8), (2, 0), (2, 3)),
  ((0, 3), (0, 5), (2, 10)),
  ((0, 3), (1, 2), (4, 5)),
  ((3, (3, 4, 5, 6, 7, 13, 14), ()),),
  (1, 1, 1, 0, 1, 0, 0, 0, 1, 1)),
 ((1, 5, 5),
  ((0, 0), (0, 1), (0, 0), (2, 1), (0, 1), (2, 0)),
  (),
  ((0, 3),),
  ((4, (0, 1, 2, 5, 7, 8), (0, 1, 1, 0)),),
  (1, 0, 1, 0, 0, 1)),
 ((1, 7, 4),
  ((0, 0), (0, 1), (0, 1), (2, 0), (0, 1), (2, 0)),
  (),
  ((0, 2),),
  ((4, (0, 1, 2, 3, 7, 8), (0, 1, 1, 0)),),
  (1, 0, 1, 0, 0, 1)),
 ((1, 7, 5),
  ((0, 0), (0, 1), (0, 1), (2, 0), (0, 1), (2, 0)),
  (),
  ((0, 3),),
  ((4, (0, 1, 2, 5, 7, 8), (0, 1, 1, 0)),),
  (0, 1, 1, 0, 0, 1)),
 ((1, 8, 2),
  ((0, 0), (0, 1), (0, 1), (2, 0), (2, 0), (2, 1)),
  (),
  ((0, 2),),
  ((4, (0, 1, 2, 3, 7, 8), (0, 1, 1, 0)),),
  (1, 1, 0, 0, 1)),
 ((3, 148, 5),
  ((0, 0), (0, 1), (0, 0), (2, 2), (0, 4), (2, 0)),
  ((2, 7), (2, 7)),
  ((0, 3),),
  ((4, (0, 1, 2, 3, 4, 7, 9, 10, 11, 12), (0, 1, 1, 0)),),
  (1, 0, 1, 0, 0, 1)),
 ((3, 194, 4),
  ((0, 0), (0, 1), (0, 2), (2, 0), (0, 4), (2, 0)),
  ((2, 7), (2, 7)),
  ((0, 2),),
  ((4, (0, 1, 2, 3, 4, 5, 9, 10, 11, 12), (0, 1, 1, 0)),),
  (1, 0, 1, 0, 0, 1)),
 ((3, 194, 5),
  ((0, 0), (0, 1), (0, 2), (2, 0), (0, 4), (2, 0)),
  ((2, 7), (2, 7)),
  ((0, 3),),
  ((4, (0, 1, 2, 3, 4, 7, 9, 10, 11, 12), (0, 1, 1, 0)),),
  (0, 1, 1, 0, 0, 1)),
 ((3, 397, 16),
  ((0, 0), (0, 4), (0, 0), (2, 3), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((0, 3), (2, 4)),
  ((4, (2, 3, 4, 7, 11, 13), (0, 1, 1, 0)),),
  (1, 1, 1, 0, 1, 0, 0, 1, 0, 1)),
 ((3, 398, 5),
  ((0, 0), (0, 4), (0, 0), (2, 3), (0, 4), (2, 0)),
  ((2, 3), (2, 7)),
  ((0, 3),),
  ((4, (2, 3, 4, 7, 11, 12), (0, 1, 1, 0)),),
  (1, 1, 1, 0, 1, 0, 0, 0, 0, 1)),
 ((3, 407, 5),
  ((0, 0), (0, 4), (0, 0), (2, 4), (2, 0), (2, 3)),
  ((0, 3), (2, 7)),
  ((0, 3),),
  ((4, (0, 1, 2, 3, 4, 8, 9, 10, 11, 12), (0, 1, 1, 0)),),
  (1, 0, 1, 0, 0, 1)),
 ((3, 438, 16),
  ((0, 0), (0, 4), (0, 1), (2, 2), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((0, 3), (2, 4)),
  ((4, (2, 3, 4, 7, 11, 13), (0, 1, 1, 0)),),
  (1, 1, 0, 1, 1, 0, 0, 1, 0, 1)),
 ((3, 463, 4),
  ((0, 0), (0, 4), (0, 4), (2, 0), (2, 0), (2, 3)),
  ((0, 3), (2, 7)),
  ((0, 2),),
  ((4, (2, 3, 4, 5, 11, 12), (0, 1, 1, 0)),),
  (1, 1, 1, 1, 0, 0, 0, 0, 0, 1)),
 ((3, 463, 5),
  ((0, 0), (0, 4), (0, 4), (2, 0), (2, 0), (2, 3)),
  ((0, 3), (2, 7)),
  ((0, 3),),
  ((4, (0, 1, 2, 3, 4, 8, 9, 10, 11, 12), (0, 1, 1, 0)),),
  (0, 1, 1, 0, 0, 1)),
 ((3, 648, 5),
  ((0, 0), (2, 3), (0, 0), (2, 4), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((0, 2),),
  ((4, (0, 1, 2, 3, 4, 7, 9, 10, 11, 13), (0, 1, 1, 0)),),
  (1, 0, 1, 0, 0, 1)),
 ((3, 648, 9),
  ((0, 0), (2, 3), (0, 0), (2, 4), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((0, 3), (1, 2)),
  ((4, (0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12), (0, 0, 1, 1)),),
  (1, 0, 1)),
 ((3, 661, 4),
  ((0, 0), (2, 3), (0, 4), (2, 0), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((0, 1),),
  ((4, (0, 1, 2, 3, 4, 5, 9, 10, 11, 13), (0, 1, 1, 0)),),
  (1, 0, 1, 0, 0, 1)),
 ((3, 661, 5),
  ((0, 0), (2, 3), (0, 4), (2, 0), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((0, 2),),
  ((4, (0, 1, 2, 3, 4, 7, 9, 10, 11, 13), (0, 1, 1, 0)),),
  (0, 1, 1, 0, 0, 1)),
 ((3, 689, 8),
  ((0, 0), (2, 4), (0, 1), (2, 2), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((0, 2), (1, 3)),
  ((4, (0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12), (0, 0, 1, 1)),),
  (1, 0, 1)),
 ((3, 790, 6),
  ((0, 1), (2, 0), (0, 2), (0, 4), (2, 2), (2, 4)),
  ((0, 3), (2, 5)),
  ((0, 1), (2, 3)),
  ((4, (0, 1, 3, 5, 6, 9, 11, 12), (0, 1, 1, 0)),),
  (0, 1, 0, 1, 1, 0, 1)),
 ((3, 795, 9),
  ((0, 1), (2, 0), (0, 2), (2, 4), (0, 4), (2, 2)),
  ((0, 3), (2, 5)),
  ((0, 3), (1, 2)),
  ((4, (0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12), (0, 0, 1, 1)),),
  (1, 0, 1)),
 ((4, 1092, 16),
  ((0, 0), (0, 2), (0, 0), (2, 12), (0, 2), (2, 0)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 3), (2, 4)),
  ((4, (1, 4, 5, 8, 13, 15), (0, 1, 1, 0)),),
  (1, 1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1)),
 ((4, 1204, 16),
  ((0, 0), (0, 2), (0, 1), (2, 12), (0, 2), (2, 0)),
  ((0, 3), (2, 12), (2, 13)),
  ((0, 3), (2, 4)),
  ((4, (1, 4, 5, 8, 13, 15), (0, 1, 1, 0)),),
  (1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 0, 1)),
 ((4, 1242, 13),
  ((0, 0), (0, 2), (0, 2), (2, 0), (0, 4), (2, 8)),
  ((0, 3), (2, 13), (2, 13)),
  ((0, 2), (3, 4)),
  ((4, (1, 4, 5, 6, 13, 15), (0, 1, 1, 0)),),
  (1, 1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1)),
 ((4, 2072, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 1), (2, 6)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 3), (1, 2), (4, 5)),
  ((4, (0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15), (0, 0, 1, 1)),),
  (1, 1, 0, 1)),
 ((4, 2081, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 2), (2, 5)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 3), (1, 2), (4, 5)),
  ((4, (0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15), (0, 0, 1, 1)),),
  (1, 1, 0, 1)),
 ((4, 2087, 51),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 4), (2, 3)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 3), (1, 2), (4, 5)),
  ((4, (0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15), (0, 0, 1, 1)),),
  (1, 1, 0, 1)),
 ((4, 2237, 16),
  ((0, 0), (0, 8), (0, 0), (2, 6), (0, 8), (2, 0)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 3), (2, 4)),
  ((4, (3, 4, 5, 8, 13, 15), (0, 1, 1, 0)),),
  (1, 1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1)),
 ((4, 2466, 16),
  ((0, 0), (0, 8), (0, 1), (2, 6), (0, 8), (2, 0)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 3), (2, 4)),
  ((4, (0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 14), (0, 0, 1, 1)),),
  (1, 0, 0, 1)),
 ((4, 2597, 16),
  ((0, 0), (0, 8), (0, 2), (2, 4), (0, 8), (2, 0)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 3), (2, 4)),
  ((4, (3, 4, 5, 8, 13, 15), (0, 1, 1, 0)),),
  (1, 1, 1, 0, 1, 1, 0, 0, 0, 1, 0, 1)),
 ((4, 2620, 16),
  ((0, 0), (0, 8), (0, 2), (2, 5), (0, 8), (2, 0)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 3), (2, 4)),
  ((4, (0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 14), (0, 0, 1, 1)),),
  (1, 0, 0, 1)),
 ((4, 2691, 16),
  ((0, 0), (0, 8), (0, 4), (2, 2), (0, 8), (2, 0)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 3), (2, 4)),
  ((4, (3, 4, 5, 8, 13, 15), (0, 1, 1, 0)),),
  (1, 1, 1, 0, 1, 1, 0, 0, 0, 1, 0, 1)),
 ((4, 2705, 16),
  ((0, 0), (0, 8), (0, 4), (2, 3), (0, 8), (2, 0)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 3), (2, 4)),
  ((4, (0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 14), (0, 0, 1, 1)),),
  (1, 0, 0, 1)),
 ((4, 2725, 13),
  ((0, 0), (0, 8), (0, 8), (2, 0), (2, 1), (2, 6)),
  ((0, 3), (0, 5), (2, 14)),
  ((0, 2), (3, 4)),
  ((4, (3, 4, 5, 6, 13, 15), (0, 1, 1, 0)),),
  (1, 1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1)),
 ((4, 2726, 13),
  ((0, 0), (0, 8), (0, 8), (2, 0), (2, 1), (2, 6)),
  ((0, 3), (0, 12), (2, 7)),
  ((0, 2), (3, 4)),
  ((4, (3, 4, 5, 6, 13, 15), (0, 1, 1, 0)),),
  (1, 1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1)),
 ((4, 2727, 13),
  ((0, 0), (0, 8), (0, 8), (2, 0), (2, 2), (2, 5)),
  ((0, 3), (0, 5), (2, 14)),
  ((0, 2), (3, 4)),
  ((4, (3, 4, 5, 6, 13, 15), (0, 1, 1, 0)),),
  (1, 1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1)),
 ((4, 2728, 13),
  ((0, 0), (0, 8), (0, 8), (2, 0), (2, 3), (2, 4)),
  ((0, 3), (0, 12), (2, 7)),
  ((0, 2), (3, 4)),
  ((4, (3, 4, 5, 6, 13, 15), (0, 1, 1, 0)),),
  (1, 1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1)),
 ((4, 3285, 57),
  ((0, 0), (2, 3), (0, 4), (0, 8), (0, 4), (0, 8)),
  ((0, 3), (2, 5), (2, 10)),
  ((0, 5), (1, 4), (2, 3)),
  ((4, (0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15), (0, 0, 1, 1)),),
  (1, 1, 0, 1)),
 ((4, 3286, 10),
  ((0, 0), (2, 3), (0, 4), (0, 8), (0, 4), (0, 8)),
  ((2, 3), (2, 5), (2, 10)),
  ((1, 4), (2, 3)),
  ((4, (0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14), (0, 0, 1, 1)),),
  (1, 0, 0, 1)),
 ((4, 5246, 51),
  ((0, 2), (0, 8), (0, 2), (0, 8), (2, 0), (2, 5)),
  ((0, 3), (0, 12), (2, 5)),
  ((0, 3), (1, 2), (4, 5)),
  ((2, (0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15), (0, 0)),),
  (1, 1)),
 ((4, 5247, 15),
  ((0, 2), (0, 8), (0, 2), (0, 8), (2, 0), (2, 5)),
  ((0, 3), (2, 5), (2, 12)),
  ((0, 3), (1, 2)),
  ((4, (0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14), (0, 0, 1, 1)),),
  (1, 0, 0, 1)),
 ((4, 5248, 51),
  ((0, 2), (0, 8), (0, 2), (0, 8), (2, 1), (2, 4)),
  ((0, 3), (0, 12), (2, 5)),
  ((0, 3), (1, 2), (4, 5)),
  ((2, (1, 3, 4, 5, 6, 7, 10, 11, 13, 14, 15), (0, 0)),),
  (0, 0, 1, 1, 1, 1)),
 ((4, 5499, 15),
  ((0, 4), (0, 8), (0, 4), (0, 8), (2, 0), (2, 3)),
  ((0, 3), (2, 5), (2, 10)),
  ((0, 3), (1, 2)),
  ((4, (0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14), (0, 0, 1, 1)),),
  (1, 0, 0, 1)),
 ((4, 5501, 51),
  ((0, 4), (0, 8), (0, 4), (0, 8), (2, 1), (2, 2)),
  ((0, 3), (0, 5), (2, 10)),
  ((0, 3), (1, 2), (4, 5)),
  ((-3, (0, 2, 3, 4, 5, 6, 7, 10, 11, 13, 14, 15), (1,)),),
  (0, 0, 1, 1))]

RAWCUT_viz_r4578 = [((3, 147, 4), ((0, 0), (0, 1), (0, 0), (2, 2), (0, 0), (2, 4)), ((2, 7), (2, 7))),
 ((3, 147, 5), ((0, 0), (0, 1), (0, 0), (2, 2), (0, 0), (2, 4)), ((2, 7), (2, 7))),
 ((3, 148, 4), ((0, 0), (0, 1), (0, 0), (2, 2), (0, 4), (2, 0)), ((2, 7), (2, 7))),
 ((3, 392, 16), ((0, 0), (0, 4), (0, 0), (2, 3), (0, 0), (2, 4)), ((0, 3), (2, 7))),
 ((3, 393, 4), ((0, 0), (0, 4), (0, 0), (2, 3), (0, 0), (2, 4)), ((2, 3), (2, 7))),
 ((3, 393, 5), ((0, 0), (0, 4), (0, 0), (2, 3), (0, 0), (2, 4)), ((2, 3), (2, 7))),
 ((3, 398, 4), ((0, 0), (0, 4), (0, 0), (2, 3), (0, 4), (2, 0)), ((2, 3), (2, 7))),
 ((3, 400, 1), ((0, 0), (0, 4), (0, 0), (2, 3), (2, 0), (2, 4)), ((0, 3), (2, 7))),
 ((3, 407, 4), ((0, 0), (0, 4), (0, 0), (2, 4), (2, 0), (2, 3)), ((0, 3), (2, 7))),
 ((3, 644, 4), ((0, 0), (2, 3), (0, 0), (2, 4), (0, 0), (2, 4)), ((0, 3), (2, 7))),
 ((3, 644, 5), ((0, 0), (2, 3), (0, 0), (2, 4), (0, 0), (2, 4)), ((0, 3), (2, 7))),
 ((3, 644, 6), ((0, 0), (2, 3), (0, 0), (2, 4), (0, 0), (2, 4)), ((0, 3), (2, 7))),
 ((3, 644, 9), ((0, 0), (2, 3), (0, 0), (2, 4), (0, 0), (2, 4)), ((0, 3), (2, 7))),
 ((3, 648, 4), ((0, 0), (2, 3), (0, 0), (2, 4), (0, 4), (2, 0)), ((0, 3), (2, 7))),
 ((3, 648, 6), ((0, 0), (2, 3), (0, 0), (2, 4), (0, 4), (2, 0)), ((0, 3), (2, 7))),
 ((3, 661, 6), ((0, 0), (2, 3), (0, 4), (2, 0), (0, 4), (2, 0)), ((0, 3), (2, 7))),
 ((4, 1001, 13), ((0, 0), (0, 2), (0, 0), (2, 2), (0, 0), (2, 12)), ((0, 3), (2, 13), (2, 13))),
 ((4, 1002, 13), ((0, 0), (0, 2), (0, 0), (2, 2), (0, 1), (2, 12)), ((0, 3), (2, 12), (2, 13))),
 ((4, 1005, 13), ((0, 0), (0, 2), (0, 0), (2, 2), (0, 4), (2, 8)), ((0, 3), (2, 13), (2, 13))),
 ((4, 2214, 16), ((0, 0), (0, 8), (0, 0), (2, 6), (0, 0), (2, 8)), ((0, 3), (2, 7), (2, 13))),
 ((4, 2269, 13), ((0, 0), (0, 8), (0, 0), (2, 8), (2, 1), (2, 6)), ((0, 3), (0, 12), (2, 7))),
 ((4, 2271, 13), ((0, 0), (0, 8), (0, 0), (2, 8), (2, 3), (2, 4)), ((0, 3), (0, 12), (2, 7)))]
OPEN_viz_r4578 = [(1, 4, 4),
 (1, 4, 5),
 (1, 5, 4),
 (1, 6, 0),
 (1, 6, 1),
 (1, 6, 2),
 (1, 8, 0),
 (1, 9, 0),
 (1, 10, 0),
 (1, 10, 1),
 (1, 10, 2),
 (1, 10, 3),
 (1, 11, 0),
 (1, 11, 1),
 (1, 11, 2),
 (1, 11, 3),
 (1, 12, 0),
 (1, 12, 1),
 (1, 13, 0),
 (1, 13, 2),
 (1, 13, 3),
 (1, 14, 0),
 (1, 14, 1),
 (1, 15, 0),
 (1, 16, 0),
 (3, 175, 5),
 (3, 217, 4),
 (3, 217, 5),
 (3, 218, 4),
 (3, 218, 5),
 (3, 365, 15),
 (3, 368, 15),
 (3, 369, 6),
 (3, 405, 13),
 (3, 406, 4),
 (3, 406, 5),
 (3, 408, 4),
 (3, 408, 5),
 (3, 439, 4),
 (3, 439, 5),
 (3, 441, 1),
 (3, 464, 4),
 (3, 464, 5),
 (3, 556, 6),
 (3, 561, 9),
 (3, 669, 1),
 (3, 669, 7),
 (3, 689, 3),
 (3, 808, 6),
 (3, 838, 2),
 (3, 838, 3),
 (3, 844, 3),
 (3, 844, 4),
 (4, 2074, 15),
 (4, 2079, 15),
 (4, 2082, 15),
 (4, 2085, 15),
 (4, 2093, 15),
 (4, 2095, 15),
 (4, 2097, 15),
 (4, 2099, 15),
 (4, 2257, 13),
 (4, 2261, 13),
 (4, 2263, 13),
 (4, 2264, 13),
 (4, 2266, 13),
 (4, 2268, 13),
 (4, 2270, 13),
 (4, 4521, 65),
 (4, 4895, 57),
 (4, 4896, 10),
 (4, 5244, 51),
 (4, 5249, 15),
 (4, 5502, 15)]
PRIOR_IDS = [(1, 4, 4),
 (1, 4, 5),
 (1, 5, 4),
 (1, 5, 5),
 (1, 6, 0),
 (1, 6, 1),
 (1, 6, 2),
 (1, 7, 4),
 (1, 7, 5),
 (1, 8, 0),
 (1, 8, 2),
 (1, 9, 0),
 (1, 10, 0),
 (1, 10, 1),
 (1, 10, 2),
 (1, 10, 3),
 (1, 11, 0),
 (1, 11, 1),
 (1, 11, 2),
 (1, 11, 3),
 (1, 12, 0),
 (1, 12, 1),
 (1, 13, 0),
 (1, 13, 2),
 (1, 13, 3),
 (1, 14, 0),
 (1, 14, 1),
 (1, 15, 0),
 (1, 16, 0),
 (3, 129, 15),
 (3, 130, 15),
 (3, 131, 6),
 (3, 147, 4),
 (3, 147, 5),
 (3, 148, 4),
 (3, 148, 5),
 (3, 175, 5),
 (3, 194, 4),
 (3, 194, 5),
 (3, 217, 4),
 (3, 217, 5),
 (3, 218, 4),
 (3, 218, 5),
 (3, 360, 51),
 (3, 361, 15),
 (3, 364, 51),
 (3, 365, 15),
 (3, 366, 15),
 (3, 367, 6),
 (3, 368, 15),
 (3, 369, 6),
 (3, 392, 16),
 (3, 392, 20),
 (3, 393, 4),
 (3, 393, 5),
 (3, 397, 16),
 (3, 397, 20),
 (3, 398, 4),
 (3, 398, 5),
 (3, 400, 1),
 (3, 400, 7),
 (3, 405, 13),
 (3, 406, 4),
 (3, 406, 5),
 (3, 407, 4),
 (3, 407, 5),
 (3, 408, 4),
 (3, 408, 5),
 (3, 438, 16),
 (3, 439, 4),
 (3, 439, 5),
 (3, 441, 1),
 (3, 463, 4),
 (3, 463, 5),
 (3, 464, 4),
 (3, 464, 5),
 (3, 544, 57),
 (3, 545, 10),
 (3, 556, 6),
 (3, 561, 9),
 (3, 644, 4),
 (3, 644, 5),
 (3, 644, 6),
 (3, 644, 9),
 (3, 648, 4),
 (3, 648, 5),
 (3, 648, 6),
 (3, 648, 9),
 (3, 661, 4),
 (3, 661, 5),
 (3, 661, 6),
 (3, 669, 1),
 (3, 669, 7),
 (3, 689, 3),
 (3, 689, 8),
 (3, 781, 57),
 (3, 782, 10),
 (3, 790, 6),
 (3, 795, 9),
 (3, 808, 6),
 (3, 825, 15),
 (3, 826, 6),
 (3, 838, 2),
 (3, 838, 3),
 (3, 844, 3),
 (3, 844, 4),
 (4, 928, 51),
 (4, 929, 15),
 (4, 930, 51),
 (4, 933, 51),
 (4, 934, 15),
 (4, 936, 15),
 (4, 937, 15),
 (4, 938, 15),
 (4, 939, 15),
 (4, 941, 15),
 (4, 950, 15),
 (4, 1001, 13),
 (4, 1001, 21),
 (4, 1002, 13),
 (4, 1002, 21),
 (4, 1005, 13),
 (4, 1005, 21),
 (4, 1006, 21),
 (4, 1092, 16),
 (4, 1092, 20),
 (4, 1204, 16),
 (4, 1204, 20),
 (4, 1242, 13),
 (4, 1242, 21),
 (4, 1243, 21),
 (4, 1457, 15),
 (4, 1485, 15),
 (4, 2067, 15),
 (4, 2068, 51),
 (4, 2069, 15),
 (4, 2072, 51),
 (4, 2074, 15),
 (4, 2078, 51),
 (4, 2079, 15),
 (4, 2081, 51),
 (4, 2082, 15),
 (4, 2083, 15),
 (4, 2084, 51),
 (4, 2085, 15),
 (4, 2087, 51),
 (4, 2089, 15),
 (4, 2090, 15),
 (4, 2091, 51),
 (4, 2092, 51),
 (4, 2093, 15),
 (4, 2094, 15),
 (4, 2095, 15),
 (4, 2096, 51),
 (4, 2097, 15),
 (4, 2098, 51),
 (4, 2099, 15),
 (4, 2100, 15),
 (4, 2214, 16),
 (4, 2214, 20),
 (4, 2237, 16),
 (4, 2237, 20),
 (4, 2257, 13),
 (4, 2261, 13),
 (4, 2263, 13),
 (4, 2264, 13),
 (4, 2266, 13),
 (4, 2268, 13),
 (4, 2269, 13),
 (4, 2269, 21),
 (4, 2270, 13),
 (4, 2271, 13),
 (4, 2271, 21),
 (4, 2466, 16),
 (4, 2597, 16),
 (4, 2620, 16),
 (4, 2691, 16),
 (4, 2705, 16),
 (4, 2725, 13),
 (4, 2726, 13),
 (4, 2726, 21),
 (4, 2727, 13),
 (4, 2728, 13),
 (4, 2728, 21),
 (4, 3176, 57),
 (4, 3177, 10),
 (4, 3285, 57),
 (4, 3286, 10),
 (4, 3441, 57),
 (4, 4521, 65),
 (4, 4895, 57),
 (4, 4896, 10),
 (4, 4932, 57),
 (4, 5243, 51),
 (4, 5244, 51),
 (4, 5245, 15),
 (4, 5246, 51),
 (4, 5247, 15),
 (4, 5248, 51),
 (4, 5249, 15),
 (4, 5375, 57),
 (4, 5376, 10),
 (4, 5496, 15),
 (4, 5498, 51),
 (4, 5499, 15),
 (4, 5501, 51),
 (4, 5502, 15)]
LATE_viz_r4578 = [((3, 838, 2),
  ((0, 2), (0, 4), (0, 2), (2, 4), (2, 0), (2, 1)),
  ((0, 3), (2, 5)),
  ((1, 2),),
  'pair-free',
  (1, 2, 3, 4, 5, 6, 11, 12),
  ((0, 1), (2, 3)),
  (0, 1, 1, 1, 1, 0, 0, 0)),
 ((3, 838, 3),
  ((0, 2), (0, 4), (0, 2), (2, 4), (2, 0), (2, 1)),
  ((0, 3), (2, 5)),
  ((1, 3),),
  'pair-free',
  (0, 1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13),
  ((0, 3), (1, 4)),
  (1, 1, 0, 0)),
 ((3, 844, 3),
  ((0, 2), (0, 4), (0, 4), (2, 2), (2, 0), (2, 1)),
  ((0, 3), (2, 5)),
  ((1, 3),),
  'pair-free',
  (0, 1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13),
  ((0, 3), (1, 4)),
  (1, 1, 0, 0)),
 ((3, 844, 4),
  ((0, 2), (0, 4), (0, 4), (2, 2), (2, 0), (2, 1)),
  ((0, 3), (2, 5)),
  ((0, 2),),
  'pair-free',
  (1, 2, 3, 4, 5, 6, 11, 12),
  ((0, 1), (2, 3)),
  (0, 1, 1, 1, 1, 0, 0, 0)),
 ((3, 405, 13),
  ((0, 0), (0, 4), (0, 0), (2, 4), (0, 1), (2, 2)),
  ((0, 3), (2, 7)),
  ((0, 2), (3, 4)),
  'neq-reduce',
  (0, 1, 7, 8, 9, 10, 12),
  (),
  ()),
 ((3, 441, 1),
  ((0, 0), (0, 4), (0, 1), (2, 2), (2, 0), (2, 4)),
  ((0, 3), (2, 7)),
  ((2, 3),),
  'neq-reduce',
  (0, 1, 5, 6, 9, 10, 11),
  (),
  ()),
 ((3, 669, 1),
  ((0, 0), (2, 4), (0, 0), (2, 4), (0, 1), (2, 2)),
  ((0, 3), (2, 7)),
  ((2, 3),),
  'neq-reduce',
  (0, 1, 7, 8, 9, 10, 11),
  (),
  ()),
 ((3, 669, 7),
  ((0, 0), (2, 4), (0, 0), (2, 4), (0, 1), (2, 2)),
  ((0, 3), (2, 7)),
  ((0, 1), (2, 3)),
  'neq-reduce',
  (0, 1, 7, 8, 9, 10, 12),
  (),
  ()),
 ((3, 689, 3),
  ((0, 0), (2, 4), (0, 1), (2, 2), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((1, 3),),
  'neq-reduce',
  (0, 1, 5, 6, 9, 10, 11),
  (),
  ()),
 ((3, 808, 6),
  ((0, 1), (2, 2), (0, 4), (2, 0), (0, 4), (2, 0)),
  ((0, 3), (2, 7)),
  ((0, 3),),
  'neq-reduce',
  (0, 1, 3, 4, 9, 10, 11),
  (),
  ()),
 ((4, 2257, 13),
  ((0, 0), (0, 8), (0, 0), (2, 8), (0, 1), (2, 6)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 2), (3, 4)),
  'neq-reduce',
  (0, 1, 2, 8, 9, 10, 11, 12, 14),
  (),
  ()),
 ((4, 2261, 13),
  ((0, 0), (0, 8), (0, 0), (2, 8), (0, 2), (2, 4)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 2), (3, 4)),
  'neq-reduce',
  (0, 1, 2, 8, 9, 10, 11, 12, 14),
  (),
  ()),
 ((4, 2263, 13),
  ((0, 0), (0, 8), (0, 0), (2, 8), (0, 2), (2, 5)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 2), (3, 4)),
  'neq-reduce',
  (0, 1, 2, 8, 9, 10, 11, 12, 14),
  (),
  ()),
 ((4, 2264, 13),
  ((0, 0), (0, 8), (0, 0), (2, 8), (0, 4), (2, 2)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 2), (3, 4)),
  'neq-reduce',
  (0, 1, 2, 8, 9, 10, 11, 12, 14),
  (),
  ()),
 ((4, 2266, 13),
  ((0, 0), (0, 8), (0, 0), (2, 8), (0, 4), (2, 3)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 2), (3, 4)),
  'neq-reduce',
  (0, 1, 2, 8, 9, 10, 11, 12, 14),
  (),
  ()),
 ((4, 2268, 13),
  ((0, 0), (0, 8), (0, 0), (2, 8), (2, 1), (2, 6)),
  ((0, 3), (0, 5), (2, 14)),
  ((0, 2), (3, 4)),
  'neq-reduce',
  (0, 1, 2, 8, 9, 10, 11, 12, 14),
  (),
  ()),
 ((4, 2270, 13),
  ((0, 0), (0, 8), (0, 0), (2, 8), (2, 2), (2, 5)),
  ((0, 3), (0, 5), (2, 14)),
  ((0, 2), (3, 4)),
  'neq-reduce',
  (0, 1, 2, 8, 9, 10, 11, 12, 14),
  (),
  ()),
 ((4, 4521, 65),
  ((0, 1), (0, 4), (0, 2), (2, 8), (0, 8), (2, 2)),
  ((0, 3), (0, 12), (2, 5)),
  ((0, 5), (1, 4), (2, 3)),
  'cut-critical',
  (),
  (2,),
  ()),
 ((4, 4895, 57),
  ((0, 1), (2, 2), (0, 4), (0, 8), (0, 4), (0, 8)),
  ((0, 3), (2, 5), (2, 10)),
  ((0, 5), (1, 4), (2, 3)),
  'eq-reduce',
  (2, 3, 6, 7, 8, 9, 14, 15),
  (),
  ()),
 ((4, 4896, 10),
  ((0, 1), (2, 2), (0, 4), (0, 8), (0, 4), (0, 8)),
  ((2, 3), (2, 5), (2, 10)),
  ((1, 4), (2, 3)),
  'eq-reduce',
  (2, 3, 6, 7, 8, 9, 13, 14),
  (),
  ()),
 ((4, 5244, 51),
  ((0, 2), (0, 8), (0, 2), (0, 8), (0, 4), (2, 1)),
  ((0, 3), (2, 5), (2, 12)),
  ((0, 3), (1, 2), (4, 5)),
  'cut-critical',
  (),
  (1,),
  ()),
 ((4, 5249, 15),
  ((0, 2), (0, 8), (0, 2), (0, 8), (2, 1), (2, 4)),
  ((0, 3), (2, 5), (2, 12)),
  ((0, 3), (1, 2)),
  'eq-reduce',
  (1, 3, 4, 5, 6, 7, 13, 14),
  (),
  ()),
 ((4, 5502, 15),
  ((0, 4), (0, 8), (0, 4), (0, 8), (2, 1), (2, 2)),
  ((0, 3), (2, 5), (2, 10)),
  ((0, 3), (1, 2)),
  'eq-reduce',
  (2, 3, 4, 5, 6, 7, 13, 14),
  (),
  ())]

OPEN_viz_r4578 = [k for k in OPEN_viz_r4578 if k not in {c[0] for c in LATE_viz_r4578}]
FIVE_viz_r4578 = [((3, 365, 15), ((0, 0), (0, 4), (0, 0), (0, 4), (0, 1), (2, 2)), ((2, 3), (2, 7)), ((0, 3), (1, 2))),
 ((3, 368, 15), ((0, 0), (0, 4), (0, 0), (0, 4), (2, 1), (2, 2)), ((0, 3), (2, 7)), ((0, 3), (1, 2))),
 ((3, 556, 6), ((0, 0), (2, 1), (0, 2), (0, 4), (2, 2), (2, 4)), ((0, 3), (2, 5)), ((0, 1), (2, 3))),
 ((3, 561, 9), ((0, 0), (2, 1), (0, 2), (2, 4), (0, 4), (2, 2)), ((0, 3), (2, 5)), ((0, 3), (1, 2))),
 ((4, 2074, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 1), (2, 6)),
  ((2, 3), (2, 5), (2, 14)),
  ((0, 3), (1, 2))),
 ((4, 2079, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 2), (2, 4)),
  ((2, 3), (2, 7), (2, 13)),
  ((0, 3), (1, 2))),
 ((4, 2082, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 2), (2, 5)),
  ((2, 3), (2, 5), (2, 14)),
  ((0, 3), (1, 2))),
 ((4, 2085, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (0, 4), (2, 2)),
  ((2, 3), (2, 7), (2, 13)),
  ((0, 3), (1, 2))),
 ((4, 2093, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 1), (2, 6)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 3), (1, 2))),
 ((4, 2095, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 2), (2, 4)),
  ((0, 3), (2, 7), (2, 13)),
  ((0, 3), (1, 2))),
 ((4, 2097, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 2), (2, 5)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 3), (1, 2))),
 ((4, 2099, 15),
  ((0, 0), (0, 8), (0, 0), (0, 8), (2, 3), (2, 4)),
  ((0, 3), (2, 5), (2, 14)),
  ((0, 3), (1, 2)))]

OPEN_viz_r4578 = [k for k in OPEN_viz_r4578 if k not in {c[0] for c in FIVE_viz_r4578}]
SEVEN_viz_r4578 = [((1, 5, 4),
  ((0, 0), (0, 1), (0, 0), (2, 1), (0, 1), (2, 0)),
  (),
  ((0, 2),),
  (1, 2, 5),
  (3, 4, 6),
  (0, 0, 1, 0, 1, 0, 0)),
 ((3, 406, 4),
  ((0, 0), (0, 4), (0, 0), (2, 4), (0, 1), (2, 2)),
  ((2, 3), (2, 7)),
  ((0, 2),),
  (1, 2, 5),
  (3, 4, 6),
  (0, 0, 1, 0, 1, 0, 0)),
 ((3, 408, 4),
  ((0, 0), (0, 4), (0, 0), (2, 4), (2, 1), (2, 2)),
  ((0, 3), (2, 7)),
  ((0, 2),),
  (1, 2, 5),
  (3, 4, 6),
  (0, 0, 1, 0, 1, 0, 0)),
 ((3, 439, 4),
  ((0, 0), (0, 4), (0, 1), (2, 2), (0, 4), (2, 0)),
  ((2, 3), (2, 7)),
  ((0, 2),),
  (1, 4, 5),
  (2, 3, 6),
  (0, 0, 0, 1, 1, 0, 0)),
 ((3, 439, 5),
  ((0, 0), (0, 4), (0, 1), (2, 2), (0, 4), (2, 0)),
  ((2, 3), (2, 7)),
  ((0, 3),),
  (1, 4, 6),
  (2, 3, 5),
  (0, 0, 0, 1, 1, 0, 0)),
 ((3, 464, 4),
  ((0, 0), (0, 4), (0, 4), (2, 0), (2, 1), (2, 2)),
  ((0, 3), (2, 7)),
  ((0, 2),),
  (1, 2, 5),
  (3, 4, 6),
  (0, 0, 1, 0, 1, 0, 0)),
 ((3, 464, 5),
  ((0, 0), (0, 4), (0, 4), (2, 0), (2, 1), (2, 2)),
  ((0, 3), (2, 7)),
  ((0, 3),),
  (1, 2, 6),
  (3, 4, 5),
  (0, 0, 1, 0, 1, 0, 0))]

OPEN_viz_r4578 = [k for k in OPEN_viz_r4578 if k not in {c[0] for c in SEVEN_viz_r4578}]
CAP_EXAMPLES=[(8, ((0, 1), (0, 2), (2, 12), (2, 192), (2, 48), (2, 192)), ((0, 3), (0, 5), (0, 10), (0, 20), (0, 40), (0, 80), (0, 160)), ()),
 (8,
  ((0, 1), (0, 2), (2, 12), (2, 192), (2, 48), (2, 192)),
  ((0, 3), (0, 5), (0, 10), (0, 20), (0, 40), (0, 80), (0, 160)),
  ((7, 8),)),
 (8, ((0, 4), (0, 16), (2, 136), (2, 96), (2, 72), (2, 160)), ((0, 3), (0, 5), (0, 9), (0, 18), (0, 34), (0, 68), (0, 144)), ()),
 (8, ((0, 4), (0, 8), (2, 144), (2, 96), (2, 80), (2, 160)), ((0, 3), (0, 5), (0, 9), (0, 18), (0, 34), (0, 68), (0, 136)), ())]
MUT = {
 "physical_crown":[("if not extend(E,P,w):rejected.append(w)","if extend(E,P,w):rejected.append(w)"),
                   ("if not extend(E,P,w):rejected","if not extend(E[1:],P,w):rejected")],
 "seven_check":[("len(set(A+B))!=6","len(set(A+B))!=7"),("if ((i<d)==(j<d)) == (old==w[j]):continue","if ((i<d)==(j<d)) != (old==w[j]):continue")],
 "five_check":[("return count >= 2","return count >= 7"),("return max(deg)>=3","return max(deg)>=5")],
 "late_check":[("if len(cut) != 2:return False","if len(cut) != 3:return False"),("if max(flaws) > 1:return False","if max(flaws) > 0:return False")],
 "partitions":[("!=(w[i]!=w[j])","==(w[i]!=w[j])"),("yield ((i,),)+p","yield p")],
 "survives":[("((0,1),(1,2),(0,2))","((0,1),)"),("if not orbit<=B:break","if not orbit&B:break")],
 "fixed_table":[("repeat=len(P)) if not extend(E,P,w)}","repeat=len(P)) if extend(E,P,w)}"),("if survives(w,B,d)","if not survives(w,B,d)")],

"bits":[("ones+=1","ones+=3"),("m &= m-1","m >>= 1")],
"push":[("1<<p[i]","2<<p[i]"),("if m&(1<<i)","if not m&(1<<i)")],
"perm_cycles":[("cycles.append(tuple(seq))","cycles.append(tuple(seq[1:]))"),("for i in range(len(p)):\n        if i in seen","for i in range(1,len(p)):\n        if i in seen")],
"tree_stamp":[("str(z)+tree_stamp","str(1-z)+tree_stamp"),("''.join(sorted(kids))","''.join(sorted(set(kids)))")],
"forest_key":[("if len(hits)!=2:return None","if len(hits)!=2:return ()"),("min(tree_stamp(E,i,-1)","max(tree_stamp(E,i,-1)")],
"forests_colored":[("if r-1-j<=4:","if r-1-j<=2:"),("if max(deg[a],deg[b])>=3","if max(deg[a],deg[b])>=2")],
"forest_aut":[("if {(z,push(p,m)) for z,m in E}==target:out.append","if {(z,push(p,m)) for z,m in E}!=target:out.append"),("sorted(z for z,m in E if m>>i&1)","sorted((z,i) for z,m in E if m>>i&1)")],
"col_hall":[("bits(s)>bits(i)","bits(s)>=bits(i)"),("union.extend([v|m for v in union])","union.extend([m for v in union])")],
"decorated":[("if any(not rn[i] and m>>i&1","if any(rn[i]<=1 and m>>i&1"),("if not col_hall(binm+tuple(coords[u] for u in sub)):continue","if not col_hall(tuple(coords[u] for u in sub)):continue")],
"rowperm":[("p.extend(list(range(at+1,at+period))+[at])","p.extend(list(range(at,at+period)))"),("rem.extend([q]*period)","rem.extend([q+1]*period)")],
"endtypes":[("cells[name]=(p,count+1)","cells[name]=(p,count+2)"),("typ[i]==typ[p[i]]","typ[i]!=typ[p[i]]")],
"fixed_cols":[("for b in masks:\n                if a&b","for b in masks:\n                if a==b or a&b"),("if end==(a,b) and not (key+block)&guard","if end==(a,b) and key and not (key+block)&guard")],
"sleeves":[("range(min(ban,m)+1)","range(1+min(ban,m,0))"),("2**q*factorial(q)","2**q")],
"verify_row":[("if k>4 or r>4+k","if k>3 or r>4+k"),("result[case]+=num*ways","result[case]+=num")],
"skeleton":[("int(j<len(x))","int(j>len(x))"),("dirs.append(t);t+=1","dirs.append(v);t+=1")],
"extend":[("7&~(state[u]|state[v])","7&~state[u]"),("if flags[u]&(1<<c):return False","if flags[u]&(1<<c):continue")],
"low_check":[("words = [(0, 1, 2)]","words = [(0, 0, 0)]"),("return max(flaws) <= 1","return max(flaws) <= 0")],
"check_cut":[("bits(ms[j]&mask)>=2","bits(ms[j]&mask)>=3"),("3*len(candidates)-2*internal<=3","3*len(candidates)-2*internal<=1")],
}
def challenge(env,name):
    g=env[name]
    if name=="physical_crown":return tuple(g(*rec) for rec in CAP_EXAMPLES)
    if name=="seven_check":return tuple(g(c) for c in SEVEN_viz_r4578)
    if name=="five_check":return tuple(g(c) for c in FIVE_viz_r4578)
    if name=="late_check":return tuple(g(c) for c in LATE_viz_r4578)
    if name=="partitions":return tuple(tuple(g(tuple(range(4)),(0,1,0,1),d)) for d in range(5))
    if name=="survives":
        W=set(product(range(3),repeat=3))
        Bs=[{w for w in W if w[0]==w[1] or w[2]==a} for a in range(3)]
        return tuple(g(w,B,d) for B in Bs for w in sorted(B) for d in range(4))
    if name=="fixed_table":
        E=((0,1),(1,2),(2,3),(3,4),(0,4))
        return tuple(g(E,p,d) for p,d in (((0,1,2),1),((0,1,1),0),((0,2,4),2)))
    if name=="bits":return tuple(g(i) for i in range(16))
    if name=="push":return tuple(g((2,0,1),m) for m in range(8))
    if name=="perm_cycles":return tuple(g(p) for p in permutations(range(4)))
    if name=="tree_stamp":return tuple(g(((0,3),(0,5),(1,9)),i,-1) for i in range(4))
    if name=="forest_key":return (g(3,((1,3),(0,6))),g(3,((1,3),(1,6),(0,5))))
    if name=="forests_colored":return tuple(g(4))
    if name=="forest_aut":return tuple(g(4,e) for e in ((),((1,3),(1,12)),((0,3),(0,5),(1,9))))
    if name=="col_hall":return tuple(g(a) for a in ((1,),(7,7),(3,3),(3,5),(3,5,9)))
    if name=="decorated":return tuple(tuple(g(5,e)) for e in ((),((0,3),),((0,3),(0,5)),((0,3),(1,6),(1,24))))
    if name=="rowperm":return g(((3,1),(2,2),(1,0)))
    if name=="endtypes":return tuple(g(p) for p in combinations_with_replacement(range(3),3))
    if name=="fixed_cols":return tuple(g(h,(0,0,1),tuple(range(6))) for h in (((1,0),),((1,2),(1,2),(1,3)),((1,2),(1,3))))
    if name=="sleeves":return tuple(g(9,b) for b in range(4))
    if name=="verify_row":return g(3)
    if name=="skeleton":return tuple(g(key[0],x,y,p) for key,x,y,p,ops,shore in LOW_viz_r4578)
    if name=="extend":
        return tuple(g(((0,1),(1,2),(0,2)),p,w) for p in ((0,1,2),(0,0,1,2)) for w in product(range(3),repeat=len(p)))
    if name=="low_check":return tuple(g(c) for c in LOW_viz_r4578)
    if name=="check_cut":return tuple(g(key[0],x,y) for key,x,y in RAWCUT_viz_r4578)+tuple(g(key[0],x,y) for key,x,y,p,ops,shore in LOW_viz_r4578)
    raise CheckError(name)
def audit():
    raw=Path(__file__).read_bytes()
    need(b"\r" not in raw and not raw.startswith(b"\xef\xbb\xbf") and max(map(len,raw.splitlines()))<=240,"source envelope")
    source=raw.decode("utf-8");body=source.split("# === END PRODUCTION CORE ===",1)[0]
    for n in ast.walk(ast.parse(source,feature_version=(3,9))):
        need(not isinstance(n,(ast.Div,ast.Assert)) and type(n).__name__!="Match","unexpected syntax")
        need(not (isinstance(n,ast.Attribute) and n.attr=="bit_count"),"new API")
        need(not (isinstance(n,ast.Constant) and isinstance(n.value,float)),"floating arithmetic")
        need(not (isinstance(n,ast.BinOp) and isinstance(n.op,ast.Pow) and isinstance(n.right,ast.UnaryOp)),"negative exponent")
    functions={n.name:n for n in ast.walk(ast.parse(body)) if isinstance(n,ast.FunctionDef)}
    need(set(functions)==set(MUT),"coverage")
    applied=set()
    for name,rows in MUT.items():
        seg=ast.get_source_segment(body,functions[name])
        expect=challenge(globals(),name)
        for a,b in rows:
            need(a!=b and a not in applied and seg.count(a)==body.count(a)==1,"anchor "+name+": "+a)
            applied.add(a);env={"CheckError":CheckError}
            exec(compile(body.replace(a,b),"<mutation>","exec"),env)
            try:need(challenge(env,name)==expect,"semantic mismatch "+name)
            except CheckError:continue
            raise CheckError("escaped "+name+": "+a)
    return len(functions),len(applied)
def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    expected=((17,0,0,0,149),(144,0,0,0,2022),(877,392,136,0,21115),(5676,3567,6252,0,282459),
              (31677,45975,123142,0,3484976),(141968,538809,2812366,0,37633762),
              (436728,4815888,60079523,222220587,58408844),(687108,24155858,551144790,1000056099,24136581))
    for i,want in enumerate(expected,1):
        got=verify_row(i);need(got==want,"independent orbit census "+str(i))
        print("r",i,"bases/ternary/one/ordinary/remainder",got)
    ids=[c[0] for c in LOW_viz_r4578]+[c[0] for c in RAWCUT_viz_r4578]+[c[0] for c in LATE_viz_r4578]+[c[0] for c in FIVE_viz_r4578]+[c[0] for c in SEVEN_viz_r4578]+list(OPEN_viz_r4578)
    need(len(ids)==len(set(ids))==207 and sorted(ids)==list(PRIOR_IDS),"residual ledger")
    need(all(low_check(c) for c in LOW_viz_r4578),"low certificate")
    need(all(check_cut(k[0],x,y) for k,x,y in RAWCUT_viz_r4578),"full-cut certificate")
    need(all(late_check(c) for c in LATE_viz_r4578),"late local certificate")
    need(all(five_check(c) for c in FIVE_viz_r4578),"five-port certificates")
    need(all(seven_check(c) for c in SEVEN_viz_r4578),"seven-port certificates")
    print("late/five/seven certificates:",len(LATE_viz_r4578),len(FIVE_viz_r4578),len(SEVEN_viz_r4578))
    print("low stars and shore:",len(LOW_viz_r4578),"additional small cuts:",len(RAWCUT_viz_r4578),"open:",len(OPEN_viz_r4578))
    caps=tuple(len(physical_crown(*c)) for c in CAP_EXAMPLES)
    need(caps[:2]==(0,0) and min(caps[2:])>0,"selected R8 physical stars")
    print("R8 physical cap rejections among 36 representatives:",caps)
    print("production functions, killed semantic mutations:",audit())
if __name__=="__main__":main()
