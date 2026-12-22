"""stage: finite boundary reduction for the h=3 matching, c=0, u=1 stratum.
All bit indices have coordinate zero least significant, colors 0,1,2.
No external data, solver, or previous-wave program is needed for this finite table.
"""
import sys
from pathlib import Path
from itertools import combinations, permutations, product
from functools import lru_cache
from collections import Counter

def mates(seq):
    if not seq:
        yield ()
        return
    a=seq[0]
    for i,b in enumerate(seq[1:]):
        for p in mates(seq[1:i+1]+seq[i+2:]):
            yield ((a,b),)+p

def good_y(ys,r):
    for m in range(1,1<<len(ys)):
        ns=set()
        for j,e in enumerate(ys):
            if (m>>j)&1: ns.update(e)
        if len(ns)<=bin(m).count('1'): return False
    return True

def keyys(ys,p):
    return tuple(sorted((s,tuple(sorted(p[j] for j in y))) for s,y in ys))

def keyxs(xs,p):
    return tuple(sorted(tuple(sorted((s,tuple(sorted(p[j] for j in e))) for s,e in pair)) for pair in xs))

def cores():
    for r in range(1,6):
        ps=list(permutations(range(r)))
        pairs=list(combinations(range(r),2))
        yp=set()
        for kind in ('X','Y2','Y3'):
            if kind!='X' and r<2: continue
            seen=set()
            for ordinary in combinations(pairs,r-1-int(kind!='X')):
                extra=([()] if kind=='X' else list(combinations(range(r),int(kind[1]))))
                for e in extra:
                    ys=tuple((0,y) for y in ordinary)+(((1,e),) if e else ())
                    if not good_y([v for s,v in ys],r): continue
                    ky=min(keyys(ys,p) for p in ps)
                    if ky in seen: continue
                    seen.add(ky)
                    aut=[p for p in ps if keyys(ky,p)==ky]
                    rem=[i for i in range(r) for _ in range(3-sum(i in y for s,y in ky))]
                    if any(sum(i in y for s,y in ky)>3 for i in range(r)): continue
                    specials=[()] if kind!='X' else [()]+[(v,) for v in sorted(set(rem))]+list(combinations(sorted(set(rem)),2))
                    for sp in specials:
                        rest=rem[:]
                        for v in sp: rest.remove(v)
                        ls=[(0,(v,)) for v in rest]
                        if kind=='X': ls.append((1,sp))
                        if len(ls)>6: continue
                        ls+=[(0,())]*(6-len(ls))
                        for mat in mates(tuple(range(6))):
                            xs=tuple((ls[a],ls[b]) for a,b in mat)
                            if any(set(i[1])&set(j[1]) for i,j in xs): continue
                            kx=min(keyxs(xs,p) for p in aut)
                            k=(r,kind,ky,kx)
                            if k not in yp:
                                yp.add(k)
                                yield k


def assemble(c):
    r,t,ys,xs=c
    rows=[item for pair in xs for item in pair]+list(ys)
    ed=[(j,j+1) for j in range(0,6,2)]
    k=len(rows)
    for i,(s,col) in enumerate(rows):
        ed.extend((i,k+j) for j in col)
    sleeve=[i for i,(s,col) in enumerate(rows) if not s]
    direct=[]
    for i,(s,col) in enumerate(rows):
        direct.extend([i]*(3-(i<6)-len(col)-(not s)))
    return ed,direct,sleeve

def wordset(c):
    ed,ds,ss=assemble(c)
    ports=ds+ss
    adj=[0]*(max(max(e) for e in ed)+1+len(ports))
    first=len(adj)-len(ports)
    for i,p in enumerate(ports):
        ed.append((p,first+i))
    vals=[0]*len(ed)
    words=0
    def rec(left):
        nonlocal words
        if not left:
            ix=sum((vals[j].bit_length()-1)*3**i for i,j in enumerate(range(len(ed)-len(ports),len(ed))))
            words |= 1<<ix
            return
        best=4
        for j in left:
            a,b=ed[j]
            mask=7&~(adj[a]|adj[b])
            n=(0,1,1,2,1,2,2,3)[mask]
            if not n:return
            if n<best:
                best=n; win=j; opts=mask
        a,b=ed[win]
        nx=left-{win}
        while opts:
            v=opts&-opts; opts-=v
            vals[win]=v; adj[a]|=v; adj[b]|=v
            rec(nx)
            adj[a]^=v; adj[b]^=v
    rec(set(range(len(ed))))
    return words,tuple(ss),len(ds)

@lru_cache(None)
def masklo(m):
    return (1<<(3**m))-1

@lru_cache(None)
def masks(m,i):
    a=3**i
    rep=masklo(m)//((1<<(9*a))-1)
    lo=(1<<a)-1
    return tuple(rep*sum(lo<<(p*a) for p in ps) for ps in [(1,5),(3,7),(2,),(6,),(0,4,8)])

def swap(B,m,i):
    a=3**i
    p,q,u,v,d=masks(m,i)
    return ((B&p)<<(2*a))|((B&q)>>(2*a))|((B&u)<<(4*a))|((B&v)>>(4*a))|(B&d)

def single(B,m):
    a=3**(m-1); mask=masklo(m-1)
    x=B&mask;y=(B>>a)&mask;z=(B>>(2*a))&mask
    return (y|z)|((x|z)<<a)|((x|y)<<(2*a))

def join(B,m):
    a=3**(m-2)
    return ((B>>a)|(B>>(2*a))|(B>>(3*a))|(B>>(5*a))|(B>>(6*a))|(B>>(7*a)))&masklo(m-2)

@lru_cache(None)
def canon(m):
    words=[]
    for w in product(range(3),repeat=m):
        if w and (w[0]!=0 or (2 in w and (1 not in w or w.index(1)>w.index(2)))): continue
        ix=sum(v*3**i for i,v in enumerate(w))
        words.append((ix,w))
    return words

@lru_cache(None)
def partitions(pos,sign):
    if not pos: return ((),)
    x=pos[0]
    passed=[((x,),)+p for p in partitions(pos[1:],sign)]
    for j in range(1,len(pos)):
        y=pos[j]
        if sign[x]!=sign[y]:
            passed.extend(((x,y),)+p for p in partitions(pos[1:j]+pos[j+1:],sign))
    return tuple(passed)

def escape(w,ix,a,b,d,bad):
    pos=tuple(i for i,c in enumerate(w) if c in (a,b))
    sign=tuple((c==a)^(i<d) for i,c in enumerate(w))
    changes=[(a+b-2*c)*3**i for i,c in enumerate(w)]
    for part in partitions(pos,sign):
        ds=[sum(changes[i] for i in block) for block in part]
        gains=[ix]
        safe=False
        for v in ds:
            new=[j+v for j in gains]
            if any(k not in bad for k in new):
                safe=True
                break
            gains+=new
        if not safe: return False
    return True

@lru_cache(65536)
def play(B,m,d):
    if not B: return (0,-1,0)
    if B==masklo(m):return (0,0,0)
    reps=[(i,w) for i,w in canon(m) if not ((B>>i)&1)]
    count=0
    while reps:
        bad=set()
        for i,w in reps:
            for perm in permutations(range(3)):
                bad.add(sum(perm[v]*3**j for j,v in enumerate(w)))
        kept=[(i,w) for i,w in reps if not any(escape(w,i,a,b,d,bad) for a,b in combinations(range(3),2))]
        if len(kept)==len(reps):return (len(bad),count,min(bad))
        reps=kept;count+=1
    return (0,count,0)

def residue(B,m,d):
    reps=[(i,w) for i,w in canon(m) if not (B>>i)&1]
    while True:
        bad=set()
        for _,w in reps:
            for p in permutations(range(3)):
                bad.add(sum(p[v]*3**j for j,v in enumerate(w)))
        kept=[(i,w) for i,w in reps if not any(escape(w,i,a,b,d,bad) for a,b in combinations(range(3),2))]
        if len(kept)==len(reps):return bad
        reps=kept

def graph(c,P):
    ed,ds,ss=assemble(c)
    n=max(max(e) for e in ed)+1
    used=set()
    for a,b in P:
        ed+= [(a,n),(b,n)];n+=1
        used.update([a,b])
    ends=ds[:]
    for a in reversed(ss):
        if a not in used:
            ed.append((a,n));ends.append(n);n+=1
    return ed,ends

def solve(ed,ends,w,skip):
    n=max(max(e) for e in ed)+1
    adj=[0]*n
    for a,v in zip(ends,w):
        bit=1<<v
        if bit&adj[a]:return False
        adj[a]|=bit
    def dfs(left):
        if not left:return True
        best=4
        for j in left:
            a,b=ed[j]
            mask=7&~(adj[a]|adj[b])
            k=(0,1,1,2,1,2,2,3)[mask]
            if not k:return False
            if k<best:best=k;win=j;opts=mask
        a,b=ed[win];nx=left-{win}
        while opts:
            bit=opts&-opts;opts-=bit
            adj[a]|=bit;adj[b]|=bit
            if dfs(nx):return True
            adj[a]^=bit;adj[b]^=bit
        return False
    return dfs(set(range(len(ed)))-{skip})


@lru_cache(None)
def continuations(active):
    if not active:return 1
    s=active[-1]
    return continuations(active[:-1])+sum(continuations(active[:i]+active[i+1:-1]) for i,t in enumerate(active[:-1]) if not(s<6 and t==(s^1)))

def inspect_core(c):
    B,ss,d=wordset(c)
    outcomes=Counter()
    unresolved=[]
    def visit(B,active,m,P):
        n=len(active)
        if not n or B in (0,masklo(m)):
            k=play(B,m,d)
            outcomes[k[:2]]+=continuations(active)
            if k[0]:
                bad=residue(B,m,d)
                reps=[w for i,w in canon(m) if i in bad]
                ed,ends=graph(c,P)
                veto=next((j for j in range(len(ed)) if not any(solve(ed,ends,w,j) for w in reps)),None)
                if veto is None:unresolved.append((P,k,m,B))
            return
        s=active[-1]
        S=single(B,m)
        for j in reversed(range(m-n,m-1)):
            S=swap(S,m,j)
        visit(S,active[:-1],m,P)
        for i,t in enumerate(active[:-1]):
            if s<6 and t==(s^1): continue
            A=B
            for j in range(m-n+i,m-2):
                A=swap(A,m,j)
            visit(join(A,m),active[:i]+active[i+1:-1],m-2,P+((s,t),))
    visit(B,ss,9,())
    return outcomes,unresolved

def theta():
    # 0,2 are outer T of the long arms. 6 is the central I of the short arm.
    return [(0,1),(2,3),(1,6),(3,6),(3,7),(0,7),(2,8),(1,8)],[0,2,6]

def theta_match(c,P):
    ed,ds,ss=assemble(c)
    if c[0]!=1 or P!=((3,0),(2,1)):return False
    if not all(x in ed for x in ((0,1),(2,3),(4,5),(1,6),(3,6))):return False
    return (4,6) in ed or (5,6) in ed

def layers(n):
    return [(q,h,c,u) for q in range(1,n+1) if not (n-q)%2 for h in range(3,n+1)
            for c in range(n+1) for u2 in [n-13*q-8*h-6*c] if u2>=0 and not u2%2 for u in [u2//2]]

RAW=384
GLUED=102

class Failed(Exception):
    pass

def check(test,tag):
    if not test:raise Failed(tag)

C0=(1,'X',(),(((0,()),(0,(0,))),((0,()),(0,(0,))),((0,(0,)),(1,()))))
C1=(1,'X',(),(((0,()),(0,(0,))),((0,()),(0,(0,))),((0,()),(1,(0,)))))
PAIR=((3,0),(2,1))

def treetest():
    check(good_y([(0,1),(0,2),(1,2,3)],4),'forest triple')
    check(not good_y([(0,1),(1,2),(2,0)],4),'cycle forbidden')
    check(not good_y([(0,1),(0,1)],3),'double edge')
    v=next(cores(),None)
    check(v==C0 and len(list(mates(tuple(range(6)))))==15,'label generation')
    pp=(2,0,1)
    check(keyys(((0,(0,2)),(1,(1,2))),pp)==((0,(1,2)),(1,(0,1))),'Y relabel')
    check(keyxs((((1,(2,)),(0,(1,0))),),pp)==(((0,(0,2)),(1,(1,))),),'X relabel')

def wordtest():
    ed,d,s=assemble(C0)
    check(d==[0,2,5,5] and s==[0,1,2,3,4],'ports')
    B,ss,d=wordset(C0)
    check(B!=0,'nonempty')
    # Precolored graph yields an independent oracle for the raw 9-port kernel.
    ed,ds,ss=assemble(C0)
    for i in [0,3,80,129,2187,6300,13058,19682]+[j for j in range(19683) if (B>>j)&1][:12]:
        w=tuple(i//3**j%3 for j in range(9))
        check(bool((B>>i)&1)==solve(ed,ds+ss,w,-1),'raw port coloring')
    check(bin(B).count('1')==RAW,'raw word count')

def bittest():
    for m in (2,3,4):
        for idx in range(3**m):
            bits=1<<idx
            w=[idx//3**j%3 for j in range(m)]
            for i in range(m-1):
                v=w[:]; v[i],v[i+1]=v[i+1],v[i]
                check(swap(bits,m,i)==1<<sum(t*3**j for j,t in enumerate(v)),'transpose')
            images=[idx+(t-w[-1])*3**(m-1) for t in range(3) if t!=w[-1]]
            check(single(bits,m)==sum(1<<x for x in images),'sleeve')
            expect=(1<<(idx%3**(m-2))) if w[-1]!=w[-2] else 0
            check(join(bits,m)==expect,'shared')
    check(continuations((0,1))==1 and continuations((0,2,3))==3,'pair count')

def gametest():
    check(len(partitions((0,1),(True,True)))==1,'same sign')
    check(len(partitions((0,1),(True,False)))==2,'opposite sign')
    # Same-shore two unequal colors: if the exterior joins both ports,
    # a synchronized swap cannot change equality. Opposite shores reverse this.
    good=sum(1<<(4*j) for j in range(3))
    check(play(good,2,2)[0]==6 and play(good,2,1)[0]==0,'game quantifiers')
    check(play(masklo(2)^good,2,1)[0]==3 and play(masklo(2)^good,2,2)[0]==0,'game parity')
    check(play(0,2,1)==(0,-1,0) and play(masklo(2),2,1)==(0,0,0),'all bad')
    check(len(canon(4))==14,'word orbits')

def cuttest():
    ed,ends=theta()
    for w in product(range(3),repeat=3):
        expected=(w[0]==w[1] or len(set(w))==3)
        check(solve(ed,ends,w,-1)==expected,'theta truth table')
    check(solve(ed,ends,(0,1,0),0),'edge deletion')
    check(not solve([(0,1),(2,1),(3,1)], [0,2,3],(0,0,0),-1),'cannot extend')
    ed,ends=graph(C0,PAIR)
    check(ends==[0,2,5,5,9] and (3,7) in ed and (0,7) in ed,'actual sleeve gluing')
    check(theta_match(C0,PAIR) and theta_match(C1,PAIR) and not theta_match(C0,()),'theta embedding')
    check(layers(39)==[(1,3,0,1)] and layers(41)==[(1,3,0,2)] and layers(43)==[(1,3,0,3),(1,3,1,0)],'orders')

def rowtest():
    out,left=inspect_core(C0)
    check(len(left)==1 and left[0][:3]==(PAIR,(30,2,5),5),'criticality residual')
    check(sum(out.values())==19,'whole row')
    c39=(4,'X',((0,(0,1)),(0,(0,2)),(0,(1,3))),(((0,(0,)),(1,(1,))),((0,(2,)),(0,(3,))),((0,(2,)),(0,(3,)))))
    dd,lost=inspect_core(c39)
    check(dd[(9,0)]==1 and not lost,'single deletion veto fires')
    B=left[0][-1];ed,ends=graph(C0,PAIR)
    for w in product(range(3),repeat=5):
        i=sum(v*3**j for j,v in enumerate(w))
        check(bool((B>>i)&1)==solve(ed,ends,w,-1),'independent glued relation')
    check(sum(1 for w in product(range(3),repeat=5) if solve(ed,ends,w,-1))==GLUED,'glued count')

def obstruction_bound(delta,k):
    # A failed Hall side S of size k. Minimal Hall loss = 1 after two
    # forbidden endpoints. Compare induced edges with the cut/odd-set bound.
    vertices=2*k+1
    forced=delta*k+1
    maxcut=delta*vertices-2*forced
    return vertices,forced,maxcut

def least_hits(rows):
    # A-X total = r+2-epsilon; X contains six original matched vertices.
    return max(0,rows-4)

def lemtest():
    for d in (3,4,6,11):
        for k in (1,2,5,11,99):
            v,e,b=obstruction_bound(d,k)
            check((v,e,b)==(2*k+1,d*((v-1)//2)+1,d-2),'single defect Hall barrier')
    check(least_hits(6)==2 and least_hits(7)==3,'large core capacity')
    # Padding a deficient Y by a fresh degree-two sleeve to a free leaf:
    # after fixing any two distinct incident colors, a free outer color exists.
    for a,b in product(range(3),repeat=2):
        ext=any(len({a,b,w})==3 and w!=z for w,z in product(range(3),repeat=2))
        check(ext==(a!=b),'padded sleeve')
    check(all(3*q+6-2>=3 for q in range(1,101)),'no overfull after theta')

def negative():
    # Compile actual mutated source into isolated namespaces; execute calls, not text-diff tests.
    src=Path(__file__).read_text(encoding='utf-8',errors='strict').split('\n    # MUTATION TABLE\n')[0]
    roots=[('forest',treetest),('word',wordtest),('bits',bittest),('game',gametest),('cut',cuttest),('row',rowtest),('lemma',lemtest)]
    # MUTATION TABLE
    jobs=[
        [('len(ns)<=bin(m)','len(ns)<bin(m)'),('for i,b in enumerate(seq[1:])','for i,b in enumerate(seq[2:])'),
         ('sorted(p[j] for j in y)','sorted(j for j in y)'),('sorted(p[j] for j in e)','sorted(j for j in e)')],
        [('if not s]','if s]'),('if not n:return','if n<=1:return'),('words |= 1<<ix','words |= 1<<(ix//3)')],
        [('(B&v)>>(4*a)','(B&v)>>(2*a)'),('(y|z)|((x|z)<<a)','(x|z)|((x|z)<<a)'),
         ('(B>>(7*a)))','(B>>(8*a)))'),('not(s<6 and t==(s^1))','True')],
        [('if sign[x]!=sign[y]','if sign[x]==sign[y]'),('(c==a)^(i<d)','(c==a)^(i>d)'),
         ('if not safe: return False','if safe: return False'),('if not B: return (0,-1,0)','if not B: return (0,0,0)')],
        [('for a,v in zip(ends,w):','for a,v in zip(ends,w[1:]):'),('set(range(len(ed)))-{skip}','set(range(len(ed)))'),
         ('(3,7),(0,7)','(3,7),(1,7)'),('n-13*q-8*h-6*c','n-13*q-8*h-4*c')],
        [('if s<6 and t==(s^1): continue','if False: continue'),('if veto is None:unresolved','if veto is not None:unresolved'),
         ('if veto is None:unresolved','if True:unresolved'),('visit(join(A,m),','visit(join(B,m),')],
        [('delta*k+1','delta*k'),('delta*vertices-2*forced','delta*vertices-forced'),('max(0,rows-4)','max(0,rows-5)'),('w!=z for w,z','w==z and w!=z for w,z')]]
    nsout=[]
    for (label,probe),batch in zip(roots,jobs):
        for old,new in batch:
            check(src.count(old)==1,'mutation uniqueness:'+old)
            scope={'__name__':'probe'}
            exec(compile(src.replace(old,new),'mutated-'+label,'exec'),scope)
            scope['RAW']=RAW;scope['GLUED']=GLUED
            try:scope[probe.__name__]()
            except (scope['Failed'],IndexError,ValueError,KeyError):pass
            else:raise Failed('survived '+label+':'+old)
        nsout.append(str(len(batch)))
    return '/'.join(nsout)


def main():
    sys.stdout.reconfigure(encoding='utf-8',newline='\n')
    sys.stderr.reconfigure(encoding='utf-8',newline='\n')
    for f in (treetest,wordtest,bittest,gametest,cuttest,rowtest,lemtest):f()
    control=negative()
    total=Counter();groups=Counter();bases=Counter();res=[]
    for c in cores():
        out,left=inspect_core(c)
        bases[c[:2]]+=1;groups[c[:2]]+=sum(out.values());total.update(out)
        for P,k,m,B in left:
            check(theta_match(c,P),'unresolved non-theta')
            res.append((c,P,k,m))
    expect=[(1,'X',2,38),(2,'X',7,406),(2,'Y2',2,102),(3,'X',16,2944),(3,'Y2',3,495),
            (3,'Y3',3,495),(4,'X',30,18660),(4,'Y2',7,3948),(4,'Y3',11,6204),(5,'X',36,78552),(5,'Y3',26,51948)]
    check(sorted((i,j,bases[i,j],n) for (i,j),n in groups.items())==expect,'classified cores / sleeves')
    check(total=={(0,0):162106,(0,1):1575,(0,2):42,(0,-1):5,(30,2):1,(66,2):1,(54,1):33,(486,1):13,
                  (6,1):9,(4374,2):1,(81,1):2,(729,2):1,(9,0):3},'all finite game layers')
    check(res==[(C0,PAIR,(30,2,5),5),(C1,PAIR,(66,2,5),5)],'final exceptions')
    print('stage | h=3 matching, c=0, one exceptional T in the core')
    print('base types 143; marked sleeve rows 163792; full-bad 5; repair depth 0/1/2 = 162106/1575/42')
    print('game residues 64; incompatible deletion 62; theta replacement 2; unexcluded 0')
    print('theta 15/27, including every all-different word; arithmetic layers 39/41/43 replayed')
    print('source mutations rejected (forest/word/bitset/game/cut/deck/lemma): '+control)
    print('conditional inheritance: port_parity_method/sleeve_game_method; n >= 13q+28, no asymptotic change')

if __name__=='__main__':main()
