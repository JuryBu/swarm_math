"""Exact finite certificates. No packages or network. Python 3.9."""
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
if hasattr(sys.stderr, "reconfigure"):
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

class MathFail(Exception):
    pass

def ck(ok, s):
    if not ok:
        raise MathFail(s)

def ident(n):
    return tuple(range(1,n+1))

def sm(a,b):
    return tuple(a[abs(j)-1]*(1 if j>0 else -1) for j in b)

def sv(a,v):
    out=[0]*len(a)
    for j,k in enumerate(a):
        out[abs(k)-1]=v[j]*(1 if k>0 else -1)
    return tuple(out)

def sq(a):
    return sm(a,a)

def tr(a):
    return sum((j>0)-(j<0) for i,j in enumerate(a,1) if abs(j)==i)

def dt(a):
    neg=sum(j<0 for j in a)
    inv=sum(abs(i)>abs(j) for i,j in itertools.combinations(a,2))
    return (-1)**(neg+inv)

def mvplus(a,b,m):
    return tuple((x+y)%m for x,y in zip(a,b))

def linear(a,b):
    return sm(a[0],b[0]),sm(a[1],b[1])

def times(a,b):
    v,w=linear(a,b)
    p=mvplus(a[2],sv(a[0],b[2]),4)
    q=mvplus(a[3],sv(a[1],b[3]),4)
    return (v,w,p,q)

def freeline(g,t):
    # Follow dual rows around every signed permutation cycle.
    done=set()
    for j in range(len(g)):
        if j in done:continue
        l=j;s=1;z=0
        while l not in done:
            done.add(l);z+=s*t[l]
            s*=1 if g[l]>0 else -1
            l=abs(g[l])-1
        if s==1 and z%4:return True
    return False

def eight():
    a=((1,-2,3,4),(2,1,-4,-3),(0,0,0,2),(2,2,0,0))
    b=((2,1,4,3),(1,-2,3,-4),(0,0,0,0),(2,2,0,0))
    c=((-1,-2,3,4),(-1,-2,-3,-4),(0,0,2,2),(0,0,0,0))
    d=((3,4,-2,1),(2,3,4,1),(0,0,0,2),(1,1,1,3))
    gs=(a,b,c,d)
    ck(dt((2,1,3,4))==-1 and dt((1,-2,3,4))==-1,'signed orientation law')
    I=(ident(4),ident(4),(0,)*4,(0,)*4)
    r=times(a,d)
    powers=[I]
    for j in range(4):powers.append(times(powers[-1],r))
    ck(powers[4]==I,'fourth power of rotation')
    flips=[times(times(powers[i],a),powers[(-i)%4]) for i in range(4)]
    ck(all(times(u,u)==I and all(times(u,v)==times(v,u) for v in flips) for u in flips),'lamplighter presentation')
    ck(times(flips[0],flips[2])==c and powers[2]==b,'alternative generator system')
    q=[I]; lab={I[0]:I};words={I[0]:''}
    for h in q:
        for k,g in enumerate(gs):
            y=times(h,g)
            if y[0] in lab:
                ck(lab[y[0]]==y,'Cayley affine relation')
            else:
                lab[y[0]]=y;q.append(y);words[y[0]]=words[h[0]]+'abcd'[k]
    ck(len(q)==64,'faithful order')
    order=Counter();ori=Counter();types=Counter();sy=[0,0,0]
    for h in q:
        u,v,t,s=h
        n=1;w=u
        while w!=ident(4):
            w=sm(w,u);n+=1
            ck(n<=64,'power order')
        order[n]+=1
        ori[dt(u)*dt(v)]+=1
        sy[0]+=tr(u)**2+tr(sq(u))
        sy[1]+=tr(v)**2+tr(sq(v))
        sy[2]+=tr(u)*tr(v)
        F=(freeline(u,t),freeline(v,s))
        types[F]+=1
        ck(n==1 or any(F),'free dual cycle')
    ck(order=={1:1,2:19,4:28,8:16},'order census')
    ck(ori=={1:32,-1:32},'orientation character')
    ck(sy==[128,128,0],'invariant blocks')
    ck(len({h[1] for h in q})==32,'companion image')
    ts={h[0] for h in q if h[0]!=ident(4) and sq(h[0])==ident(4)}
    lookup={w:u for u,w in words.items()}
    counts=[]
    for word in ('a','b','c','bdd','abdd','dddd'):
        u=lookup[word] if word in lookup else ident(4)
        if word not in lookup:
            for tag in word:u=sm(u,gs['abcd'.index(tag)][0])
        C={v for v in ts if any(sm(g[0],u)==sm(v,g[0]) for g in q)}
        ck(bool(C),'distinct involution class')
        counts.append(len(C));ts-=C
    ck(not ts and counts==[4,4,2,4,4,1],'involution classes')
    return types

def circle_test():
    # Finite shadow of the two analytically bounded axis/diagonal rules.
    for n in (2,4,8,16,32):
        good=lambda u,v: (u*v==0 or (u-v)%n==0 or (u+v)%n==0)
        ok=[]
        for u,v in itertools.product(range(n),repeat=2):
            if not good(u,v):continue
            # all combinations of (u,v) and its quarter turn (-v,u)
            if all(good((a*u-b*v)%n,(a*v+b*u)%n) for a,b in itertools.product(range(n),repeat=2)):
                ok.append((u,v))
        ck(all(2*(u-v)%n==0 and 2*(u+v)%n==0 for u,v in ok),'cross character bound')
        ck(len(ok)==(4 if n==2 else 8),'quarter-turn orbit census')
    # 7-dimensional local bounds.
    v=math.prod(5**4-5**i for i in range(4));q=1
    while v%3==0:q*=3;v//=3
    ck(q==9 and 3**3>q,'3-adic kernel budget')
    tern=list(itertools.product(range(3),repeat=3))
    lines={min(v,tuple(2*x%3 for x in v)) for v in tern if any(v)}
    def invariant(v):
        rows=[(v[0],-v[1],-v[2]),(-v[0],v[1],-v[2]),(v[2],v[0],v[1])]
        return all(tuple(x%3 for x in w) in (v,tuple(2*x%3 for x in v)) for w in rows)
    ck(len(lines)==13 and not any(invariant(v) for v in lines),'ternary lines and dual planes')

I2=(1,0,0,1); J=(0,2,1,0); U=(1,1,0,1)
def mm(a,b):
    x,y,z,t=a;p,q,r,s=b
    return ((x*p+y*r)%3,(x*q+y*s)%3,(z*p+t*r)%3,(z*q+t*s)%3)
def mi(a):
    x,y,z,t=a
    return (t,-y%3,-z%3,x)
def mvec(a,v):
    x,y,z,t=a;p,q=v
    return ((x*p+y*q)%3,(z*p+t*q)%3)
def minus(a):
    return tuple(-x%3 for x in a)

def ec(k,s,y):
    x,z=y
    if s:x,z=x-z,-z
    if k==1:return -z,x-z
    if k==2:return z-x,-x
    return x,z
def dz(k,s):
    return 0 if s else (2 if k==0 else -1)
def em(a,b):
    out=[]
    for i,k,s,p in b:
        j,l,z,q=a[i]
        out.append((j,(l+(-1)**z*k)%3,s^z,mvplus(q,ec(l,z,p),12)))
    return tuple(out)
def etrace(E):
    return sum(dz(k,s) for i,(j,k,s,p) in enumerate(E) if j==i)
def efree(E):
    # Invariant covector on a single cycle (sufficient whenever it succeeds).
    for i in range(4):
        j=i;k=s=0;p=(0,0)
        while True:
            j,l,z,q=E[j]
            p=mvplus(q,ec(l,z,p),12);k=(l+(-1)**z*k)%3;s^=z
            if j==i:break
        for h in itertools.product(range(-2,3),repeat=2):
            dot=lambda x:sum(a*b for a,b in zip(h,x))
            if (dot(ec(k,s,(1,0))),dot(ec(k,s,(0,1))))==h and dot(p)%12:return True
    return False

def cubic(v,binary):
    r=[x%12 for x in v]
    if binary:r[0]+=12*(sum(x//12 for x in v)%2)
    return tuple(r)
def cfree(S,v,binary):
    for h in itertools.product(range(-2,3),repeat=3):
        if not (all(x%2==0 for x in h) or binary and all(x%2 for x in h)):continue
        if sv(S,h)==h and sum(x*y for x,y in zip(h,v))%24:return True
    return False

def older():
    AS=[I2];L={I2:(ident(3),(0,0,0))}
    Sgen=((J,(1,-2,-3),(6,0,6)),(U,(2,3,1),(0,0,0)))
    for a in AS:
        A,t=L[a]
        for b,B,u in Sgen:
            c=mm(a,b);X=sm(A,B);s=cubic(tuple(x+y for x,y in zip(t,sv(A,u))),True)
            if c not in L:AS.append(c);L[c]=(X,s)
            else:ck(L[c]==(X,s),'binary lift relations')
    ck(len(AS)==24,'binary tetrahedral order')
    lines=lambda a:min(mvec(a,(1,0)),mvec(minus(a),(1,0)))
    normal=lambda a:sv(L[a][0],(1,1,1))
    stab={}
    for s in range(2):
        a=minus(I2) if s else I2
        for k in range(3):
            stab[a]=(k,s);a=mm(a,U)
    # templates 9, 11, and the single reusable binary group for 15+4j.
    for mode in (9,11,15):
        nine=mode==9;binary=mode==15
        if nine:
            AA=[I2,J,mm(J,J),mi(J)];lab=lines;dim=2
        else:
            AA=AS if binary else [a for a in AS if a==I2 or a!=minus(I2) and a<minus(a)]
            lab=normal;dim=3
        can=lambda a:a if nine or binary or a in AA else minus(a)
        rr={};rrlist=[]
        for a in AS:
            key=lab(a)
            if key not in rr:rr[key]=len(rr);rrlist.append(a)
        ck(len(rr)==4,'induction index')
        act=lambda a,p:mvec(a,p) if nine else tuple(x%3 for x in sv(L[a][0],p))
        def make(p,a):
            E=[];W=[]
            for i,r in enumerate(rrlist):
                g=mm(a,r);j=rr[lab(g)];inv=mi(rrlist[j]);d=mm(inv,g);k,s=stab[d]
                pp=act(inv,p)
                if nine:
                    x,y=pp;kk=y;ss=s;v=mvplus((4*x,-4*x),ec(y,0,(4*k,0)),12)
                else:
                    kk=sum(pp)%3;ss=0;v=(4*k%12,-4*k%12)
                E.append((j,kk,ss,v));W.append((j+1)*(-1)**s)
            if nine:return tuple(E),tuple(),(3*AA.index(a),)
            A,t=L[a];f=8 if binary else 4
            return tuple(E),tuple(W) if binary else tuple(),cubic(tuple(t[i]+f*p[i] for i in range(3)),binary)
        acts={(p,a):make(p,a) for p in itertools.product(range(3),repeat=dim) for a in AA}
        def hm(h,g):
            p,a=h;r,b=g
            return mvplus(p,act(a,r),3),can(mm(a,b))
        zero=(0,)*dim;one=(zero,I2)
        hg = [(tuple(int(i == j) for i in range(dim)), I2) for j in range(dim)]
        hg += [(zero, can(a)) for a in ((J,) if nine else (J, U))]
        # Distinct finite linear representations. Test every Cayley edge.
        lin=set();sums=[0]*6
        for h,(E,W,t) in acts.items():
            p,a=h;A=L[a][0];lin.add((None if nine else A,tuple((j,k,s) for j,k,s,q in E),W))
            for g in hg:
                D,Y,u=acts[g];EE,WW,tt=acts[hm(h,g)]
                nt=mvplus(t,u,12) if nine else cubic(tuple(x+y for x,y in zip(t,sv(A,u))),binary)
                ck(em(E,D)==EE and (not W or sm(W,Y)==WW) and nt==tt,'induced Cayley edge')
            free=(any(t) if nine else cfree(A,t,binary)) or efree(E)
            ck(h==one or free,'every prior affine element free')
            perm=tuple(j+1 for j,k,s,q in E)
            orient=(1 if nine else dt(A))*((-1)**sum(s for j,k,s,q in E))
            ck(orient==1 and (not W or dt(W)==1),'prior determinants')
            e0=(1 if nine else tr(A))+etrace(E);e2=(1 if nine else tr(sq(A)))+etrace(em(E,E))
            for k in range(6):
                r=e0+(k*tr(W) if W else 0);s=e2+(k*tr(sq(W)) if W else 0);sums[k]+=r*r+s
        n=len(acts);ck(len(lin)==n and n=={9:36,11:324,15:648}[mode],'prior faithful holonomy')
        ix=range(1,6) if binary else [0]
        for k in ix:
            dimS=(2+k*k if binary else 3 if nine else 2)
            ck(sums[k]==2*n*dimS,'entire prior symmetric cone dimension')

MUTATIONS=[
("return tuple(a[abs(j)-1]*(1 if j>0 else -1) for j in b)","return tuple(a[abs(j)-1] for j in b)"),
("out[abs(k)-1]=v[j]*(1 if k>0 else -1)","out[abs(k)-1]=v[j]"),
("return sm(a,a)","return a"),
("if abs(j)==i)","if abs(j)!=i)"),
("neg=sum(j<0 for j in a)","neg=0"),
("inv=sum(abs(i)>abs(j) for i,j in itertools.combinations(a,2))","inv=0"),
("return tuple((x+y)%m for x,y in zip(a,b))","return tuple((x-y)%m for x,y in zip(a,b))"),
("return sm(a[0],b[0]),sm(a[1],b[1])","return sm(a[0],b[0]),sm(b[1],a[1])"),
("p=mvplus(a[2],sv(a[0],b[2]),4)","p=mvplus(a[2],b[2],4)"),
("q=mvplus(a[3],sv(a[1],b[3]),4)","q=mvplus(a[3],b[3],4)"),
("done.add(l);z+=s*t[l]","done.add(l);z+=2*s*t[l]"),
("if s==1 and z%4:return True","if s==-1 and z%4:return True"),
("a=((1,-2,3,4),(2,1,-4,-3),(0,0,0,2),(2,2,0,0))","a=((1,-2,3,4),(2,1,-4,-3),(0,0,0,0),(2,2,0,0))"),
("b=((2,1,4,3),(1,-2,3,-4),(0,0,0,0),(2,2,0,0))","b=((2,1,4,3),(1,-2,3,-4),(0,0,0,0),(0,0,0,0))"),
("c=((-1,-2,3,4),(-1,-2,-3,-4),(0,0,2,2),(0,0,0,0))","c=((-1,-2,3,4),(-1,-2,-3,-4),(0,0,0,0),(0,0,0,0))"),
("d=((3,4,-2,1),(2,3,4,1),(0,0,0,2),(1,1,1,3))","d=((3,4,-2,1),(2,3,4,1),(0,0,0,2),(1,1,1,1))"),
("gs=(a,b,c,d)","gs=(a,b,c)"),
("ori[dt(u)*dt(v)]+=1","ori[dt(u)**2]+=1"),
("sy[0]+=tr(u)**2+tr(sq(u))","sy[0]+=tr(u)**2-tr(sq(u))"),
("sy[1]+=tr(v)**2+tr(sq(v))","sy[1]+=tr(v)**2-tr(sq(v))"),
("sy[2]+=tr(u)*tr(v)","sy[2]+=tr(u)**2"),
("good=lambda u,v: (u*v==0 or (u-v)%n==0 or (u+v)%n==0)","good=lambda u,v: (u*v==0 or (u-v)%n==0)"),
("(a*v+b*u)%n) for a,b","(a*v-b*u)%n) for a,b"),
("v=math.prod(5**4-5**i for i in range(4));q=1","v=math.prod(5**3-5**i for i in range(3));q=1"),
("if s:x,z=x-z,-z","if s:x,z=x+z,-z"),
("if k==1:return -z,x-z","if k==1:return z,x-z"),
("if k==2:return z-x,-x","if k==2:return x-z,-x"),
("return 0 if s else (2 if k==0 else -1)","return 1 if s else (2 if k==0 else -1)"),
("out.append((j,(l+(-1)**z*k)%3,s^z,mvplus(q,ec(l,z,p),12)))",
 "out.append((j,(l+k)%3,s^z,mvplus(q,ec(l,z,p),12)))"),
("if binary:r[0]+=12*(sum(x//12 for x in v)%2)","if binary:r[0]+=12*(sum(x//12 for x in v)%3)"),
("Sgen=((J,(1,-2,-3),(6,0,6)),(U,(2,3,1),(0,0,0)))","Sgen=((J,(1,-2,-3),(0,0,6)),(U,(2,3,1),(0,0,0)))"),
("kk=sum(pp)%3;ss=0;v=(4*k%12,-4*k%12)","kk=sum(pp)%3;ss=0;v=(0,0)"),
("A,t=L[a];f=8 if binary else 4","A,t=L[a];f=4 if binary else 4"),
("if nine:return tuple(E),tuple(),(3*AA.index(a),)","if nine:return tuple(E),tuple(),(6*AA.index(a)%12,)"),
]
def base():
    types=eight();circle_test();older()
    return (
        'dim8: order 64; 63 nonidentity affine obstructions; '
        'symmetric blocks 1+1; orientation 32/32\n'
        'prior: faithful orders 36,324,648; symmetric dimensions '
        '3,2,3,6,11,18,27; all nonidentity elements free\n'
    )

def mutate():
    source=Path(__file__).read_text(encoding='utf8')
    code,table=source.split('\nMUTATIONS=',1)
    args = (['-B'] if sys.dont_write_bytecode else [])
    args += (['-S'] if sys.flags.no_site else []) + (['-O'] * sys.flags.optimize)
    key='%s,%s,%s'%(int(sys.dont_write_bytecode),sys.flags.no_site,sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for j,(a,b) in enumerate(MUTATIONS):
            if code.count(a)!=1 or '\n' in a+b:raise ValueError(('mutation anchor',j))
            path=Path(tmp).joinpath('mathematical_%02d.py'%j)
            with open(path, 'w', encoding='utf-8', newline='\n') as _fh:
                _fh.write(code.replace(a, b) + '\nMUTATIONS=' + table)
            p=subprocess.run([sys.executable,*args,str(path),'--child',key],capture_output=True,timeout=50)
            if p.returncode != 19 or not p.stdout.startswith(b'MATH:') or p.stderr:
                raise ValueError(('uncertified', j, p.returncode, p.stdout, p.stderr))
    return 'physical one-line mathematical mutants killed: %d/%d\n'%(len(MUTATIONS),len(MUTATIONS))
if __name__=='__main__':
    if '--child' in sys.argv:
        got = '%s,%s,%s' % (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
        if sys.argv[-1] != got:
            raise ValueError('runtime flags')
        try:base()
        except MathFail as err:
            print('MATH:'+str(err));sys.exit(19)
    else:
        s=base()
        if '--mutate' in sys.argv:s+=mutate()
        sys.stdout.write(s)
