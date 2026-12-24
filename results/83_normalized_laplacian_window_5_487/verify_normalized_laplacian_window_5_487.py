# Exact rooted graph-complement normalized Laplacian window 5..487 verifier, Python 3.9+.
import sys
from math import gcd, isqrt
from itertools import combinations, combinations_with_replacement, product

def ck(flag, msg):
    if not flag:
        raise ValueError(msg)

from operator import floordiv as quo

def lcm(a,b):
    return quo(a*b,gcd(a,b))

def bits(t):
    a,b=divmod(t,3)
    return (b==0,a!=0,a!=1,b==1)

def typemap(v):
    return tuple(bits(i) for i in range(9)).index(tuple(v))

M1=tuple(typemap((not v[2],not v[0],not v[3],not v[1])) for v in map(bits,range(9)))
M2=tuple(M1[i] for i in M1)
M3=tuple(M2[i] for i in M1)
# The path-complement relabeling has order four.
def canonical(cnt):
    return all(cnt<=tuple(cnt[i] for i in m) for m in (M1,M2,M3))

def partial(n,T):
    E={(0,1),(1,2),(2,3)}
    F={(0,2),(0,3),(1,3)}
    for i,t in enumerate(T,4):
        for j,v in enumerate(bits(t)):
            (E if v else F).add((j,i))
    return E,F

def matrix(n,E,F):
    m=[[(2-n)*int(i==j) for j in range(n)] for i in range(n)]
    for A,w,s in ((E,n-2,-1),(F,1,1)):
        for i,j in A:
            m[i][i]+=w;m[j][j]+=w;m[i][j]+=s*w;m[j][i]+=s*w
    return m

def reduced(m):
    return [[u+m[0][0]-r[0]-v for u,v in zip(r[1:],m[0][1:])] for r in m[1:]]

def pdet(m):
    a=[r[:] for r in m]
    d=1
    for i,row in enumerate(a):
        p=row[i]
        if p<=0:return False
        for j in range(i+1,len(a)):
            r=a[j];h=r[i]
            for k in range(j,len(a)):
                r[k]=quo(p*r[k]-h*row[k],d);a[k][j]=r[k]
        d=p
    return True

def cof4(a,b,c,d,e,f,g,h,i,j):
    p=a*e-b*b
    if a<=0 or p<=0:return False
    q=a*f-b*c;r=a*g-b*d
    s=a*h-c*c;t=a*i-c*d;u=a*j-d*d
    v=p*s-q*q
    return v>0 and v*(p*u-r*r)>(p*t-q*r)**2

I,J=zip(*combinations_with_replacement(range(4),2))
def smallform(n,flip):
    K=lcm(lcm(3,n),2*n-3)
    E,F=partial(4,())
    if flip:E,F=F,E
    # Diagonal subtraction uses the order of the full graph.
    m=matrix(n,E,F)
    m0=[K*m[i][j] for i,j in zip(I,J)]+[K]*4+[0]
    tabs=[]
    for t in range(9):
        row=[bool(x)^flip for x in bits(t)]
        w=[2-n if z else 1 for z in row]
        g=[n-2 if z else 1 for z in row]
        d=sum(g)-(n-2);q=quo(K,d)
        ck(q*d==K,"ground")
        v=[int(i==j)*K*g[i]-q*w[i]*w[j] for i,j in zip(I,J)]
        tabs.append(tuple(v+[-q*u for u in w]+[q]))
    return tuple(m0),tabs

def smpd(a):
    s=a[14];h=a[10:14]
    return cof4(*(u*s+h[i]*h[j] for i,j,u in zip(I,J,a)))

def exact_tree(n,T):
    E,F=partial(n,T)
    A=reduced(matrix(n,E,F));B=reduced(matrix(n,F,E))
    pairs=tuple(combinations(range(3,n-1),2))
    def step(M,i,j,w,s):
        M[i][i]+=w;M[j][j]+=w;M[i][j]+=s*w;M[j][i]+=s*w
    def rec(U):
        if pdet(A) or pdet(B):return 1
        ck(U,"nonpositive leaf")
        # Choose a free pair using integer separating directions.
        x=wit(A);y=wit(B)
        en=lambda v,i,j:(n-2)*(v[i]-v[j])**2
        sn=lambda v,i,j:(v[i]+v[j])**2
        xx=1+sum(u*u for u in x);yy=1+sum(v*v for v in y)
        def score(t):
            i,j=t
            s0=max(en(x,i,j)*yy,sn(y,i,j)*xx)
            s1=max(sn(x,i,j)*yy,en(y,i,j)*xx)
            return (8*min(s0,s1)+max(s0,s1),t)
        i,j=max(U,key=score);V=U-{(i,j)}
        step(A,i,j,n-2,-1);step(B,i,j,1,1);z=rec(V)
        step(A,i,j,2-n,-1);step(B,i,j,-1,1)
        step(A,i,j,1,1);step(B,i,j,n-2,-1);z+=rec(V)
        step(A,i,j,-1,1);step(B,i,j,2-n,-1)
        return 1+z
    return rec(set(pairs))

def wit(m):
    a=[r[:] for r in m];d=1
    for i,r in enumerate(a):
        p=r[i]
        if p<=0:
            x=[0]*len(a);x[i]=1
            for k in range(i-1,-1,-1):
                u=sum(a[k][j]*x[j] for j in range(k+1,i+1));v=a[k][k]
                g=gcd(u,v);v=quo(v,g);u=quo(u,g)
                for j in range(k+1,i+1):x[j]*=v
                x[k]=-u
            return x
        for j in range(i+1,len(a)):
            for k in range(j,len(a)):
                a[j][k]=quo(p*a[j][k]-a[j][i]*r[k],d);a[k][j]=a[j][k]
        d=p
    raise ValueError("direction")

from functools import lru_cache
Z5=tuple(combinations_with_replacement(range(5),2))

@lru_cache(24000)
def local(n,ts,edges,flip):
    k=len(ts);aa=[];W=[];dgs=[]
    for idx,t in enumerate(ts):
        row=[v^flip for v in bits(t)]
        w=[2-n if z else 1 for z in row]+[1]
        deg=sum(n-2 if z else 1 for z in row)-(n-2)
        W.append(w);dgs.append(deg)
        aa.append([deg*int(idx==j) for j in range(k)]+w[:])
    for i,j,b in edges:
        w,s=(n-2,-1) if b^flip else (1,1)
        aa[i][i]+=w;aa[j][j]+=w;aa[i][j]+=s*w;aa[j][i]+=s*w
    prev=1
    for i in range(k):
        R=aa[i];v=R[i]
        for j,S in enumerate(aa):
            if i!=j:
                u=S[i]
                for l in range(k+5):
                    if l!=i:S[l]=quo(v*S[l]-u*R[l],prev)
                S[i]=0
        prev=v
    T=[r[k:] for r in aa]
    K=lcm(lcm(3,n),2*n-3);D=lcm(K,prev)
    corr=[sum(quo(D,d)*w[i]*w[j] for w,d in zip(W,dgs))-quo(D,prev)*sum(w[i]*r[j] for w,r in zip(W,T)) for i,j in Z5]
    g=D
    for a in corr:g=gcd(g,a)
    return (quo(D,g),tuple(quo(a,g) for a in corr),prev,T)

def ten(m):
    return [[m[0],m[1],m[2],m[3]],[m[1],m[4],m[5],m[6]],
            [m[2],m[5],m[7],m[8]],[m[3],m[6],m[8],m[9]]]

def quicktree(n,T,ar,br):
    m=len(T);K=lcm(lcm(3,n),2*n-3)
    pairs=frozenset(combinations(range(m),2))
    def pack(a):
        x=ten(a)
        for i in range(4):x[i].append(a[10+i])
        x.append(list(a[10:14])+[-a[14]])
        return tuple(x[i][j] for i,j in Z5)
    roots=[pack(a) for a in (ar,br)]
    i4=(0,1,2,3,5,6,7,9,10,12)
    l4=(4,8,11,13)
    def cut(cps,flip):
        A=roots[flip];den=K;data=[]
        for ids,ts,es in cps:
            d,c,s,W=local(n,ts,es,flip)
            new=lcm(den,d);u=quo(new,den);v=quo(new,d)
            A=tuple(u*a+v*b for a,b in zip(A,c));den=new
            data.append((ids,s,W))
        ss=-A[14];vv=tuple(A[i] for i in l4)
        t=tuple(A[k]*ss+vv[i]*vv[j] for i,j,k in zip(I,J,i4))
        if cof4(*t):return None
        x=wit(ten(t))
        # Inessential edge-order heuristic, rounded to bounded integers.
        z=sum(a*b for a,b in zip(vv,x));y=[v*ss for v in x]+[z]
        cset={j for ids,s,W in data for j in ids}
        keys=[None]*m
        for ids,s,W in data:
            for idx,r in zip(ids,W):keys[idx]=(-sum(a*b for a,b in zip(r,y)),s)
        for j in range(m):
            if j not in cset:
                row=bits(T[j]);w=[2-n if b^flip else 1 for b in row]+[1]
                s=sum(n-2 if b^flip else 1 for b in row)-(n-2)
                keys[j]=(-sum(a*b for a,b in zip(w,y)),s)
        lim=max([abs(v) for v in y[:4]]+[ceilq(abs(a),b) for a,b in keys]+[1])
        return [quo(256*a,lim*b) for a,b in keys]
    def rec(cps,free):
        x=cut(cps,False)
        if x is None:return 1
        y=cut(cps,True)
        if y is None:return 1
        ck(free,"nonpositive leaf")
        xx=1+sum(a*a for a in x);yy=1+sum(a*a for a in y)
        def score(p):
            i,j=p
            a=max((n-2)*(x[i]-x[j])**2*yy,(y[i]+y[j])**2*xx)
            b=max((x[i]+x[j])**2*yy,(n-2)*(y[i]-y[j])**2*xx)
            return (8*min(a,b)+max(a,b),p)
        i,j=max(free,key=score);rest=[];sel={i,j};eds=[]
        for ids,ts,es in cps:
            if i in ids or j in ids:
                sel.update(ids)
                eds.extend((ids[a],ids[b],c) for a,b,c in es)
            else:rest.append((ids,ts,es))
        ids=tuple(sorted(sel));ix={a:k for k,a in enumerate(ids)}
        ts=tuple(T[a] for a in ids)
        e=tuple((ix[a],ix[b],c) for a,b,c in eds)
        V=free-{(i,j)}
        return 1+sum(rec(rest+[(ids,ts,tuple(sorted(e+((ix[i],ix[j],c),))))],V) for c in (True,False))
    return rec([],pairs)

def finite(n):
    A,ta=smallform(n,False);B,tb=smallform(n,True)
    cnt=[0]*9;T=[];acc=[0,0,0,0]
    def gen(t,rem,A,B):
        if t==8:
            cnt[8]=rem;acc[0]+=1
            if not canonical(tuple(cnt)):return
            acc[1]+=1
            ar=tuple(x+rem*y for x,y in zip(A,ta[8]));br=tuple(x+rem*y for x,y in zip(B,tb[8]))
            if smpd(ar) or smpd(br):
                return
            acc[2]+=1
            T=tuple(v for v,k in enumerate(cnt) for j in range(k))
            acc[3]+=quicktree(n,T,ar,br);return
        for k in range(rem+1):
            cnt[t]=k;gen(t+1,rem-k,A,B)
            A=tuple(x+y for x,y in zip(A,ta[t]))
            B=tuple(x+y for x,y in zip(B,tb[t]))
    gen(0,n-4,A,B);return tuple(acc)
def ceilq(a,b):
    return -quo(-a,b)

def ceilroot(a):
    return isqrt(a)+int(isqrt(a)**2!=a)

def grid(n,D=2048):
    K=1000000;q=n-1
    s=(q*q,q*(q-2),q*q-8*q+8)
    ck(min(s)>0,"spread")
    table=[]
    for i in range(D):
        j=i+1;c=ceilroot(D*D-i*i)
        e=min(K,ceilq(K*(n*j*j-2*D*D),(n-3)*D*D))
        if e<0:continue
        h=ceilq(2*K*q**4,sum(v*v for v in s));z=0
        for k,w in enumerate(s,1):
            z+=w;r=2*k*j+ceilroot(2*k*(n-2*k)*(D*D-i*i))
            h=min(h,ceilq(K*r*r*q**4,n*D*D*z*z))
        table.append((i,c,e,h))
    margin=K*K;total=0
    for i,c,e,h in reversed(table):
        if (n-2)*e < (n-3)*K:break
        for j,f,g,u in table:
            if j>i:break
            v=quo(K*max(0,i*j-c*f),D*D)
            margin=min(margin,K*K+v*v-e*u-g*h);total+=1
    ck(margin>0 and total>0,"grid")
    return total,margin
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from math import comb
from random import Random
from hashlib import sha256

def connected(n,E):
    seen={0}
    for k in range(n):
        old=len(seen)
        for i,j in E:
            if i in seen or j in seen:seen.update((i,j))
        if len(seen)==old:break
    return len(seen)==n

def cmpgap(n,E):
    if not connected(n,E):return -1
    d=[0]*n
    for i,j in E:d[i]+=1;d[j]+=1
    A=[[(n-3)*d[i]*int(i==j) for j in range(n)] for i in range(n)]
    for i,j in E:A[i][j]=A[j][i]=1-n
    # Columns d[0] e_i - d[i] e_0 give a basis of the weighted kernel.
    M=[[d[0]*d[0]*A[i][j]-d[0]*(d[i]*A[0][j]+d[j]*A[i][0])+d[i]*d[j]*A[0][0]
        for j in range(1,n)] for i in range(1,n)]
    # Symmetric elimination. A zero diagonal of a PSD matrix has a zero row.
    den=1;zero=False
    for i,row in enumerate(M):
        p=row[i]
        if p<0:return -1
        if p==0:
            if any(row[i+1:]):return -1
            zero=True;continue
        for j in range(i+1,len(M)):
            for k in range(j,len(M)):
                num=p*M[j][k]-M[j][i]*row[k]
                M[j][k],r=divmod(num,den)
                ck(r==0,"division")
                M[k][j]=M[j][k]
        den=p
    return int(not zero)

def ext(n,E):
    if n%2==0:return False
    for v in range(n):
        if any(v in pair for pair in E):continue
        S={i for i in range(n) if i!=v}
        a=min(S)
        B={j for j in S if tuple(sorted((a,j))) in E}
        if len(B)*2==n-1 and E=={tuple(sorted((i,j))) for i in S-B for j in B}:return True
    return False

def labelled(n):
    ed=list(combinations(range(n),2));U=set(ed);eq=0
    for mask in range(1<<len(ed)):
        E={e for i,e in enumerate(ed) if mask&(1<<i)}
        gap=max(cmpgap(n,E),cmpgap(n,U-E))
        ck(gap>=0 and (gap==0)==(ext(n,E) or ext(n,U-E)),"small graph")
        eq+=int(gap==0)
    return len(range(1<<len(ed))),eq

def samples():
    rng=Random(696);count=0;eq=0
    for n in range(7,31):
        allp=list(combinations(range(n),2));U=set(allp);m=quo(n,2)
        base=[{(i,j) for i,j in allp if j<m or i>=m},
              {(i,j) for i,j in allp if j<m or i<m<=j and rng.getrandbits(1)},
              {(i,j) for i,j in allp if min(j-i,n-j+i)<=2}]
        if n%2:base.append({(i,j) for i,j in allp if 0<i<=m<j})
        for A in base:
            for k in (0,1,2,3):
                E=A^set(rng.sample(allp,k))
                z=max(cmpgap(n,E),cmpgap(n,U-E))
                ck(z>=0 and (z==0)==(ext(n,E) or ext(n,U-E)),"family")
                count+=1;eq+=int(z==0)
    return count,eq

def tail():
    q=39
    s=(q*q,q*(q-2),q*q-8*q+8)
    # 1208 per thousand is an upper bound for (1+sqrt(2))*0.5.
    ck(1416**2>2*1000**2,"radical")
    ck(1000*37*sum(w*w for w in s)>2*q**4*(1208*37+2000),"tail40")
    return sum(w*w for w in s)

def probe():
    ck(tuple(sorted(set(M1)))==tuple(range(9)) and M3!=M1 and all(M1[v]==j for j,v in enumerate(M3)),"symmetry")
    ck(bits(8)==(False,True,True,False),"bits")
    ck((M1[0],M1[1],M1[2])==(1,4,7),"root action")
    rng=Random(228)
    for k in range(160):
        mat=[[rng.randrange(-3,4) for i in range(4)] for j in range(4)]
        a=[[sum(mat[i][l]*mat[j][l] for l in range(4))-int(i==j)*k%5 for j in range(4)] for i in range(4)]
        ck(cof4(*(a[i][j] for i,j in zip(I,J)))==pdet(a),"minor")
    for T in combinations_with_replacement(range(9),3):
        E,F=partial(7,T);a,b=smallform(7,False)
        x=tuple(c+sum(b[t][i] for t in T) for i,c in enumerate(a))
        ck(smpd(x)==pdet(reduced(matrix(7,E,F))),"root Schur")
    ck(finite(7)==(165,43,1,3),"order7")
    ck(finite(8)==(495,129,2,6),"order8")
    ck(finite(9)==(1287,327,11,43),"order9")
    ck(labelled(5)==(1024,30),"order5")
    ck(max(cmpgap(4,{(0,1),(1,2),(2,3)}),cmpgap(4,{(0,2),(0,3),(1,3)}))==-1,"order4")
    ck(grid(18)==(149283,4623550288),"critical")
    ck(tail()>0,"tail")

def mutations():
    # These are real first-occurrence edits to a fresh physical source copy.
    changes=[
      ("a!=0,a!=1","a==0,a!=1"),
      ("not v[2],not v[0]","not v[1],not v[0]"),
      ("cnt<=tuple","cnt<tuple"),
      ("E={(0,1),(1,2),(2,3)}","E={(0,1),(1,3),(2,3)}"),
      ("m[0][0]-r[0]-v","m[0][0]+r[0]-v"),
      ("a*h-c*c","a*h+c*c"),
      ("p*u-r*r","p*u+r*r"),
      ("q=quo(K,d)","q=quo(K,d)+1"),
      ("w[i]*w[j] for i,j in zip(I,J)","w[i]*w[j]+1 for i,j in zip(I,J)"),
      ("h[i]*h[j] for i,j,u","-h[i]*h[j] for i,j,u"),
      ("r[k:] for r in aa","r[k-1:] for r in aa"),
      ("ss=-A[14]","ss=A[14]"),
      ("(q-2),q*q-8*q+8","(q-3),q*q-8*q+8"),
      ("n*j*j-2*D*D","n*j*j-3*D*D"),
      ("2*k*j+ceilroot","2*k*j+1+ceilroot"),
      ("i*j-c*f","i*j+c*f"),
      ("(n-3)*K:break","(n-2)*K:break"),
      ("(n-3)*d[i]*int","(n-4)*d[i]*int"),
      ("zero=True;continue","zero=False;continue"),
      ("1208*37+2000","1308*37+2000")]
    src=Path(__file__).read_bytes()
    for k,(old,new) in enumerate(changes):
        a=old.encode("ascii");b=new.encode("ascii");pos=src.index(a);ck(pos<src.index(b"def mutations()"),"edit site")
        with TemporaryDirectory() as d:
            f=Path(d).joinpath("mutant.py");f.write_bytes(src[:pos]+b+src[pos+len(a):])
            p=run([sys.executable,"-B","-S",str(f),"--probe"],capture_output=True)
            ck(p.returncode!=0 and b"SyntaxError" not in p.stderr,"escaped mutant "+str(k))
    return len(changes)

def main():
    if sys.argv[1:]==["--probe"]:
        probe();return
    if sys.argv[1:]==["--mutations"]:
        print("physical edits rejected",mutations());return
    if len(sys.argv)==3 and sys.argv[1]=="--order":
        print(finite(int(sys.argv[2])));return
    ck(len(sys.argv)==1,"arguments")
    probe()
    print("labelled",labelled(5),labelled(6))
    print("perturbations",samples())
    for n in range(5,18):
        a=finite(n)
        ck(a[0]==comb(n+4,8),"histograms")
        print("order",n,*a,flush=True)
    rows=[grid(n) for n in range(18,40)]
    print("grid",len(rows),sum(x for x,y in rows),min(y for x,y in rows))
    print("tail40",tail())
    print("physical edits rejected",mutations())
    print("PASS")

if __name__=="__main__":
    main()
