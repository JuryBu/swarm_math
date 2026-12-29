"""Exact rational cusp witnesses. No downloads or third-party dependencies."""
import itertools
import json
import math
import os
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
if hasattr(sys.stderr, "reconfigure"):
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

class CertificateError(Exception):
    pass

def ck(truth, tag):
    if not truth:
        raise CertificateError(tag)

def mul(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*b)) for row in a)

def act(a,v):
    return tuple(sum(x*y for x,y in zip(row,v)) for row in a)

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def ident(n):
    return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))

def tr(a):
    return tuple(zip(*a))

I=ident(2)
Z=((-1,0),(0,-1))
R=((0,-1),(1,-1))
CON=((1,-1),(0,-1))
MU=(1,-1)
V=(1,0)
D=12
def canon(a):
    return tuple(tuple(x%3 for x in r) for r in a)
def fm(a,b):
    return canon(mul(a,b))
def inv(a):
    (a,b),(c,d)=a
    return canon(((d,-b),(-c,a)))
def plus(p,q):
    return tuple((x+y)%3 for x,y in zip(p,q))
def gm(h,k):
    p,a=h
    q,b=k
    return plus(p,act(a,q)),fm(a,b)
J=canon(((0,-1),(1,0)))
U=((1,1),(0,1))
O=(0,0)
GE=(O,I)
GX=((1,0),I)
GY=((0,1),I)
GJ=(O,J)
GU=(O,U)
def power(m,e):
    a=ident(len(m))
    for _ in range(e):
        a=mul(a,m)
    return a

def affine(a,b,mod=D):
    x,t=a
    y,s=b
    return mul(x,y),tuple(v%mod for v in add(t,act(x,s)))

def simplex(p,a,j):
    # normal form X^x Y^y U^k Z^z; stabilizer of the line or its oriented vector
    x,y=p
    e=a[0][0]
    k=(e*a[0][1])%3
    z=int(e==2)
    ck(a==canon(((e,e*k),(0,e))) and (not j or not z),'stabilizer')
    ax=(I,tuple(4*x*w for w in MU))
    ay=(power(R,y),O)
    unit=(power(R,j),tuple(4*w for w in V))
    au=(I,O)
    for _ in range(k):
        au=affine(au,unit)
    az=(CON if z else I,O)
    return affine(affine(ax,ay),affine(au,az))

def slist():
    ans=[]
    for a,b,c,d in itertools.product(range(3),repeat=4):
        if (a*d-b*c)%3==1:
            ans.append(((a,b),(c,d)))
    return tuple(ans)
SL=slist()
def cosets(oriented):
    def key(a):
        h=tuple(x[0] for x in a)
        return h if oriented else min(h,tuple((-x)%3 for x in h))
    reps={}
    for a in (I,)+SL:
        reps.setdefault(key(a),a)
    return key,tuple(reps.values())
COS0=cosets(False)
COS1=cosets(True)
def induced(h,kind):
    p,a=h
    key,reps=COS1 if kind==1 else COS0
    ix={key(r):i for i,r in enumerate(reps)}
    actions=[]
    for r in reps:
        s=fm(a,r)
        l=ix[key(s)]
        ri=inv(reps[l])
        c=fm(ri,s)
        ps=tuple(x%3 for x in act(ri,p))
        if kind==4:
            f=(((1 if c[0][0]==1 else -1,),),(0,))
        else:
            f=simplex(ps,c,kind)
        actions.append((l,)+f)
    return actions

def d3coords(a,t):
    # Columns b1=e1+e2, b2=e1+e3, b3=e2+e3.
    b=((1,1,0),(1,0,1),(0,1,1))
    inv2=((1,1,-1),(1,-1,1),(-1,1,1))
    m=mul(mul(inv2,a),b)
    v=act(inv2,t)
    ck(all(y%2==0 for row in m for y in row) and all(y%2==0 for y in v),'D3 basis')
    return tuple(tuple(y//2 for y in row) for row in m),tuple((y//2)%D for y in v)

def d3table():
    i=d3coords(((1,0,0),(0,-1,0),(0,0,-1)),(6,0,6))
    u=d3coords(((0,0,1),(1,0,0),(0,1,0)),(0,0,0))
    tab={I:(ident(3),(0,0,0))}
    todo=[I]
    for x in todo:
        for y,b in ((J,i),(U,u)):
            h=fm(y,x)
            c=affine(b,tab[x])
            if h not in tab:
                todo.append(h)
                tab[h]=c
            ck(tab[h]==c,'binary tetrahedral three-torus relations')
    ck(len(tab)==24,'binary tetrahedral group size')
    return tab

def pieces(h,n,tab):
    p,a=h
    blocks=induced(h,0)
    if n==9:
        powers=(I,J,fm(J,J),fm(fm(J,J),J))
        t=powers.index(a)
        return [(0,((1,),),(3*t,))]+[(i+1,m,v) for i,m,v in blocks]
    raise ValueError('small model only')

def comp(B,C):
    ans=[]
    for i,m,t in C:
        j,f,s=B[i]
        a,b=affine((f,s),(m,t))
        ans.append((j,a,b))
    return tuple(ans)

def evenperm(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
def det(a):
    n=len(a)
    return sum(evenperm(p)*math.prod(a[i][j] for i,j in enumerate(p)) for p in itertools.permutations(range(n)))
def detfull(B):
    w=[len(t) for i,m,t in B]
    idx=[i for i,m,t in B]
    sign=sum(w[k]*w[l] for k in range(len(B)) for l in range(k+1,len(B)) if idx[k]>idx[l])
    return (-1)**sign*math.prod(det(m) for i,m,t in B)

def primitive(rows):
    # Zero initial rows discarded; normalize at the earliest nonzero coefficient.
    piv={}
    for row in rows:
        row={i:F(x) for i,x in row.items() if x}
        while row:
            k=min(row)
            if k not in piv:
                v=F(1,row[k])
                piv[k]={i:w*v for i,w in row.items()}
                break
            u=row[k]
            for i,w in piv[k].items():
                z=row.get(i,0)-u*w
                if z: row[i]=z
                else: row.pop(i,None)
    return piv

def fullcols(B):
    starts=[]
    n=0
    for _,m,_t in B:
        starts.append(n)
        n+=len(m)
    return [tuple((starts[k]+i,x) for i,x in enumerate(c) if x)
            for k,m,_t in B for c in tr(m)]

def symbasis(gen,n):
    pairs=list(itertools.combinations_with_replacement(range(n),2))
    ix={p:i for i,p in enumerate(pairs)}
    eqs=[]
    for b in gen:
        c=fullcols(b)
        for i,j in pairs:
            s={ix[i,j]:-1}
            for l,x in c[i]:
                for k,y in c[j]:
                    v=ix[min(k,l),max(k,l)]
                    s[v]=s.get(v,0)+x*y
            eqs.append(s)
    piv=primitive(eqs)
    free_cols=[i for i in range(len(pairs)) if i not in piv]
    basis=[]
    for k in free_cols:
        v={k:F(1)}
        for i in sorted(piv,reverse=True):
            w=-sum(x*v.get(j,0) for j,x in piv[i].items() if i!=j)
            if w: v[i]=w
        ck(all(not sum(x*v.get(j,0) for j,x in r.items()) for r in eqs),'full fixed basis')
        basis.append(v)
    return pairs,eqs,len(basis)

def free(B):
    # Follow each cycle. A primitive invariant dual row with nonintegral shift
    # forbids a fixed point for *all* lattice translates.
    used=set()
    for s,(_,m,t) in enumerate(B):
        if s in used: continue
        k=s
        a=ident(len(t))
        v=(0,)*len(t)
        while k not in used:
            used.add(k)
            l,m,t=B[k]
            a,v=affine((m,t),(a,v))
            k=l
        ck(k==s,'permutation cycle closure')
        r=len(v)
        if a==ident(r) and any(x%D for x in v):
            return True
        # Small dual search is a sufficient certificate, not an assumption of necessity.
        for row in itertools.product(range(-1,2),repeat=r):
            if act(tr(a),row)==row and sum(x*y for x,y in zip(row,v))%D:
                return True
    return False

def basis_spec(n,elts,gens):
    a2=((2,-1),(-1,2))
    bg3=((2,1,1),(1,2,1),(1,1,2))
    if n==9:
        # Derive the two J-orbits on the four induced planes.
        indices={1,2,3,4}
        orbs=[]
        while indices:
            k=min(indices)
            orb={b[k][0] for b in elts}
            orbs.append(orb)
            indices-=orb
        ck(sorted(map(len,orbs))==[2,2],'two two-plane orbits')
        return [({0},((1,),))]+[(q,a2) for q in orbs]
    tail = [(set(range(5+4*j, 9+4*j)), ((1,),)) for j in range((n-11)//4)]
    return [({0}, ident(3) if n==11 else bg3), (set(range(1, 5)), a2)] + tail

def squareclass(x):
    ck(x>0,'positive squareclass')
    n=x.numerator*x.denominator
    r=math.isqrt(n)
    return r*r==n

LINCACHE={}
def lin3(a,tab):
    # A4 rotation in ordinary cubic coordinates, from the D3-coordinate linear part.
    b=((1,1,0),(1,0,1),(0,1,1))
    c=((1,1,-1),(1,-1,1),(-1,1,1))
    if a not in LINCACHE:
        LINCACHE[a]=tuple(tuple(x//2 for x in row) for row in mul(mul(b,tab[a][0]),c))
    return LINCACHE[a]

def quotient(a):
    return min(a,canon(tuple(tuple(-x for x in row) for row in a)))

def hprod(g,h,tab,n):
    p,a=g
    q,b=h
    c=fm(a,b)
    return plus(p,act(lin3(a,tab),q)),quotient(c) if n==11 else c

def tetrapieces(h,n,tab):
    p,a=h
    m,v=tab[a]
    if n==11:
        b=((1,1,0),(1,0,1),(0,1,1))
        first=(0,lin3(a,tab),tuple((x+4*y)%D for x,y in zip(act(b,v),p)))
    else:
        w=(4*(p[0]+p[1]-p[2]),4*(p[0]-p[1]+p[2]),4*(-p[0]+p[1]+p[2]))
        first=(0,m,tuple((x+y)%D for x,y in zip(v,w)))
    # Four exactly tetrahedral normals, SL2 acting through A4, stabilizer of (1,1,1).
    def key(r):
        return act(lin3(r,tab),(1,1,1))
    reps={}
    for r in (I,)+SL:
        reps.setdefault(key(r),r)
    reps=tuple(reps.values())
    ix={key(r):i for i,r in enumerate(reps)}
    tail=[]
    for r in reps:
        ar=fm(a,r)
        j=ix[key(ar)]
        l=inv(reps[j])
        c=fm(l,ar)
        y=sum(act(lin3(l,tab),p))%3
        # Stabilizer is +/- U^k; MU is rotation-fixed modulo three.
        k=c[0][0]*c[0][1]%3
        ck(c==canon(((c[0][0],c[0][0]*k),(0,c[0][0]))),'tetrahedral stabilizer')
        tail.append((1+j,power(R,y),tuple(4*k*x%D for x in MU)))
    base=[first]+tail
    for j in range((n-11)//4):
        base.extend((i+5+4*j,m,v) for i,m,v in induced((O,a),4))
    return base

def theorem(n):
    tab=d3table()
    small=n==9
    zero=GE if small else ((0,0,0),quotient(I) if n==11 else I)
    if small:
        Hgen=(GX,GY,GJ)
        prod=gm
        blocks=lambda h:pieces(h,n,tab)
    else:
        qrep=quotient if n==11 else lambda a:a
        Hgen = tuple((tuple(int(i==j) for i in range(3)), qrep(I)) for j in range(3))
        Hgen = Hgen + (((0, 0, 0), qrep(J)), ((0, 0, 0), qrep(U)))
        prod=lambda g,h:hprod(g,h,tab,n)
        blocks=lambda h:tetrapieces(h,n,tab)
    table={zero:tuple(blocks(zero))}
    q=[zero]
    matrices=[tuple(blocks(g)) for g in Hgen]
    for h in q:
        for g,b in zip(Hgen,matrices):
            k=prod(g,h)
            if k not in table:
                table[k]=tuple(blocks(k))
                q.append(k)
            ck(comp(b,table[h])==table[k],'complete Cayley relations')
    count=36 if small else (324 if n==11 else 648)
    ck(len(q)==count,'group order')
    lin={tuple((k,m) for k,m,t in b) for b in table.values()}
    ck(len(lin)==count,'faithful linear holonomy')
    hist={}
    # Every element is tested, without reducing to conjugacy or prime order.
    witnesses=0
    for h,b in table.items():
        ck(detfull(b)==1,'orientation')
        if h!=zero:
            ck(free(b),'nontrivial cyclic restriction')
            witnesses+=1
        x=prod(h,zero); o=1
        while x!=zero:
            x=prod(h,x);o+=1
            ck(o<=24,'finite order')
        hist[o]=hist.get(o,0)+1
    pairs,eqs,dim=symbasis(matrices,n)
    forms=basis_spec(n,list(table.values()),matrices)
    k=(n-11)//4 if not small else 0
    ck(dim==(3 if small else 2+k*k),'symmetric fixed dimension')
    starts=[]
    j=0
    for k,m,v in table[zero]:
        starts.append(j);j+=len(m)
    ck(j==n,'tangent dimension')
    spans=[]
    cross=1
    for subset,base in forms:
        e = {(starts[k]+i, starts[k]+j): x
             for k in subset for i, row in enumerate(base)
             for j, x in enumerate(row) if i <= j}
        vec=[e.get(pair,0) for pair in pairs]
        ck(all(not sum(x*vec[k] for k,x in eq.items()) for eq in eqs),'displayed basis invariance')
        spans.append({i:x for i,x in enumerate(vec) if x})
        rank=len(base)*len(subset)
        disc=F(det(base))**len(subset)
        # A scaled even block of rank 4k and square discriminant has
        # identical local invariants for every scalar, at all places.
        if rank%2==0:
            ck(rank%4==0 and squareclass(disc),'universal Hasse scaling')
            cross*=disc
        else:
            ck(rank==(1 if n==9 else 3),'unique odd block')
    ck(squareclass(F(cross)) and len(primitive(spans))==len(forms),'orthogonal independence')
    return [n,len(q),sorted(hist.items()),witnesses,dim]

def auxiliary():
    # Normalize by the odd block: identity on 1 or 3 coordinates; each A2
    # diagonalizes to <2,6> up to squares (LDL pivots 2 and 3/2).
    # For each neutral isotypic part of scale x, cross terms use its square
    # determinant. The scaled fourfold I has local Hasse (x,x)^6=1.
    # The following computes all formal Hilbert pair parities in (scale,2,3),
    # after the odd block scale has been normalized to 1, *without* specializing p.
    from collections import Counter
    for case in (9,11,15,19,23,27,31):
        dims=(2,2) if case==9 else (4,)
        terms=[]
        for j,count in enumerate(dims):
            lab='s'+str(j)
            for i in range(count):
                terms.extend(((lab,'2'),(lab,'2','3')))
        for j in range(max(0,(case-11)//4)):
            terms.extend([('q'+str(j),)]*4)
        symbols=Counter()
        for u,v in itertools.combinations(terms,2):
            for x in u:
                for y in v:
                    symbols[tuple(sorted((x,y)))]+=1
        ck(not any(v%2 for v in symbols.values()),'all-place normalized Hasse polynomial')
    # The mod-3 tetrahedral representation has no proper nonzero subspace:
    # check every line and every dual line, giving the planes via annihilators.
    t=d3table()
    rots=[lin3(a,t) for a in SL]
    def line(v):
        a=tuple(x%3 for x in v)
        b=tuple((-x)%3 for x in v)
        return min(a,b)
    lines={line(v) for v in itertools.product(range(3),repeat=3) if any(v)}
    ck(len(lines)==13,'projective plane order three')
    for v in lines:
        ck(len({line(act(a,v)) for a in rots})>1,'no mod-three invariant line')
        ck(len({line(act(tr(a),v)) for a in rots})>1,'no mod-three invariant plane')
    g=math.prod(5**4-5**i for i in range(4))
    ck(g%9==0 and g%27!=0,'GL4 three-part')
    for x,y in itertools.product(lines,repeat=2):
        ck(any(sum(a*b for a,b in zip(x,v))%3 and sum(a*b for a,b in zip(y,v))%3
               for v in lines),'two proper kernels cannot cover')
def run():
    auxiliary()
    return [theorem(n) for n in (9,11,15,19,23,27,31)]

# Physical mutation harness begins.
MUT=[
('R=((0,-1),(1,-1))','R=((0,1),(1,-1))',9),
('CON=((1,-1),(0,-1))','CON=((1,1),(0,-1))',9),
('MU=(1,-1)','MU=(1,1)',9),
('V=(1,0)','V=(0,0)',9),
('ax=(I,tuple(4*x*w for w in MU))','ax=(I,tuple(3*x*w for w in MU))',9),
('ay=(power(R,y),O)','ay=(power(R,0),O)',9),
('az=(CON if z else I,O)','az=(I,O)',9),
('t=powers.index(a)','t=2*powers.index(a)',9),
('return min(a,canon(tuple(tuple(-x for x in row) for row in a)))','return a',11),
('return plus(p,act(lin3(a,tab),q)),quotient(c) if n==11 else c',
 'return plus(p,q),quotient(c) if n==11 else c', 11),
('((1,0,0),(0,-1,0),(0,0,-1)),(6,0,6)','((1,0,0),(0,-1,0),(0,0,-1)),(0,0,6)',11),
('((1,0,0),(0,-1,0),(0,0,-1)),(6,0,6)','((1,0,0),(0,-1,0),(0,0,-1)),(6,0,0)',11),
('((0,0,1),(1,0,0),(0,1,0)),(0,0,0)','((0,1,0),(0,0,1),(1,0,0)),(0,0,0)',11),
('tuple((x+4*y)%D for x,y in zip(act(b,v),p))','tuple(x%D for x in act(b,v))',11),
('tuple((x+4*y)%D for x,y in zip(act(b,v),p))','tuple((x+3*y)%D for x,y in zip(act(b,v),p))',11),
('w=(4*(p[0]+p[1]-p[2]),','w=(4*(p[0]+p[1]+p[2]),',15),
('4*(p[0]-p[1]+p[2]),4*(-p[0]+p[1]+p[2]))','4*(p[0]-p[1]+p[2]),4*(p[0]+p[1]+p[2]))',15),
('y=sum(act(lin3(l,tab),p))%3','y=sum(p)%3',11),
('k=c[0][0]*c[0][1]%3','k=c[0][1]%3',11),
('tuple(4*k*x%D for x in MU)','tuple(0 for x in MU)',11),
('tuple(4*k*x%D for x in MU)','tuple(6*k*x%D for x in MU)',11),
('1 if c[0][0]==1 else -1','1 if c[0][0]==1 else 1',15),
('return canon(((d,-b),(-c,a)))','return canon(((d,b),(-c,a)))',9),
('return tuple((x+y)%3 for x,y in zip(p,q))','return tuple((x-y)%3 for x,y in zip(p,q))',9),
('return mul(x,y),tuple(v%mod for v in add(t,act(x,s)))','return mul(x,y),tuple(v%mod for v in add(t,s))',9),
('v=ix[min(k,l),max(k,l)]','v=ix[min(k,l),min(k,l)]',9),
('a2=((2,-1),(-1,2))','a2=((2,1),(1,2))',9),
('bg3=((2,1,1),(1,2,1),(1,1,2))','bg3=((2,0,1),(0,2,1),(1,1,2))',15),
('disc=F(det(base))**len(subset)','disc=F(det(base))',9),
('ck(rank%4==0 and squareclass(disc)','ck(rank%8==0 and squareclass(disc)',9),
('ck(dim==(3 if small else 2+k*k)','ck(dim==(3 if small else 2+k)',19),
('sum(x*y for x,y in zip(row,v))%D','sum(x*y for x,y in zip(row,v))%1',11),
]

def mutations():
    source=Path(__file__).read_text(encoding='utf-8')
    before,after=source.split('# Physical mutation harness begins.',1)
    flags=[]
    if sys.flags.dont_write_bytecode: flags+=['-B']
    if sys.flags.no_site: flags+=['-S']
    if sys.flags.optimize: flags+=['-'+'O'*sys.flags.optimize]
    frozen='%d:%d:%d'%(sys.flags.dont_write_bytecode,sys.flags.no_site,sys.flags.optimize)
    with tempfile.TemporaryDirectory() as td:
        for i,(old,new,n) in enumerate(MUT):
            ck(before.count(old)==1 and old!=new,'mutation site '+str(i))
            path=Path(td).joinpath('mathematical_%02d.py'%i)
            orig=before.replace(old,new)+'# Physical mutation harness begins.'+after
            ck(sum(x!=y for x,y in zip(orig.splitlines(),source.splitlines()))==1,'single line')
            with open(path, 'w', encoding='utf-8', newline='\n') as _fh:
                _fh.write(orig)
            test=subprocess.run([sys.executable]+flags+[str(path),'--child',str(n),frozen],
                                stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=40)
            if not (test.returncode==3 and test.stdout.startswith(b'MATH_FAIL:') and not test.stderr):
                msg = 'mutation not mathematically killed ' + str(i) + ' '
                raise CertificateError(msg + repr((test.returncode, test.stdout, test.stderr)))
    return len(MUT)

if __name__=='__main__':
    try:
        if sys.argv[1:2]==['--child']:
            flags='%d:%d:%d'%(sys.flags.dont_write_bytecode,sys.flags.no_site,sys.flags.optimize)
            if flags!=sys.argv[3]:
                sys.exit(5)
            theorem(int(sys.argv[2]))
            sys.exit(0)
        ck(sys.argv[1:] in ([],['--mutate']),'arguments')
        result={'cases':run()}
        if sys.argv[1:]:
            result['physical_mathematical_mutants_killed']=mutations()
        print(json.dumps(result,separators=(',',':')))
    except CertificateError as exc:
        print('MATH_FAIL:'+str(exc))
        sys.exit(3)
