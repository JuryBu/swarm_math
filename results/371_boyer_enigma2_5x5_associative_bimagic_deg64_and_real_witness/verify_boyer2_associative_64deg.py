"""Zero-float exact verifier for associative 5x5 bimagic squares (Python >=3.9 stdlib).
Run normally, or --mutate for finite adversarial mutations in physical files.
No CAS, downloads, manuscript companion programs, floating-point test oracles.
"""
from fractions import Fraction as Q
from itertools import product, combinations
import os
import sys
import subprocess
import tempfile
import ast

sys.stdout.reconfigure(encoding="utf-8", newline="\n")

def qdiv(a, b):
    qa = a if isinstance(a, Q) else Q(a)
    qb = b if isinstance(b, Q) else Q(b)
    return Q(qa.numerator * qb.denominator, qa.denominator * qb.numerator)

def pdiv(a, b):
    return P(a) * (P(b) ** -1)

class Failed(Exception):
    pass

def ck(v, label):
    if not v:
        raise Failed(label)

# Sparse Laurent polynomials: 8 ordinary vars, i^2=-1 and eps^2=0.
Z = (0,)*10
class P:
    def __init__(self, p=0):
        self.p = (p.p if isinstance(p,P) else
                  {k:Q(v) for k,v in p.items() if v} if isinstance(p,dict) else
                  {Z:Q(p)} if p else {})
    def __add__(self,b):
        r=self.p.copy()
        for k,v in P(b).p.items(): r[k]=r.get(k,0)+v
        return P(r)
    __radd__=__add__
    def __neg__(self): return P({k:-v for k,v in self.p.items()})
    def __sub__(self,b): return self+-P(b)
    def __rsub__(self,b): return P(b)+-self
    def __mul__(self,b):
        r={}
        for x,u in self.p.items():
            for y,v in P(b).p.items():
                k=tuple(a+b for a,b in zip(x,y))
                if k[-1]>=2: continue
                a=u*v
                if k[-2]>=2: k=k[:-2]+(0,k[-1]); a=-a
                r[k]=r.get(k,0)+a
        return P(r)
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:
            # Monomial Laurent unit, optionally perturbed by a first jet.
            a=P({k:v for k,v in self.p.items() if k[-1]==0})
            ck(len(a.p)==1,"nonmonomial inversion")
            k,v=next(iter(a.p.items()))
            x=P({tuple(-j for j in k[:8])+(k[8],0):qdiv((-1)**k[8], v)})
            return (x-(self-a)*x*x)**(-n)
        ans=P(1); base=self
        while n:
            if n%2: ans=ans*base
            n//=2
            if n: base=base*base
        return ans
    def __truediv__(self,b): return self*P(b)**-1
    def __rtruediv__(self,b): return P(b)*self**-1
    def __eq__(self,b): return self.p==P(b).p
    def coef(self,k): return self.p.get(k,Q(0))
    def deriv(self,j):
        r={}
        for k,c in self.p.items():
            if k[j]:
                e=list(k); e[j]-=1; r[tuple(e)]=c*k[j]
        return P(r)
    def val(self, a):
        ans=Q(0)
        for k,c in self.p.items():
            ck(not any(k[len(a):]),"unassigned variable")
            for t,u in zip(k,a):
                if t: c*=u**t
            ans+=c
        return ans
def key(*indices):
    k=[0]*10
    for i in indices:k[i]+=1
    return tuple(k)
X=[P({key(i):1}) for i in range(8)]
I=P({key(8):1}); eps=P({key(9):1})
def rows(s):return [list(map(Q,r.split())) for r in s.strip().splitlines()]
def eliminate(M):
    a=[list(map(Q,r)) for r in M]
    n=len(a); w=len(a[0]); j=0; det=Q(1)
    for k in range(w):
        m=next((s for s in range(j,n) if a[s][k]),None)
        if m is None:continue
        if m!=j:a[j],a[m]=a[m],a[j];det=-det
        p=a[j][k];det*=p
        a[j]=[qdiv(u, p) for u in a[j]]
        for s in range(j+1,n):
            q=a[s][k]
            if q:a[s]=[c-q*b for c,b in zip(a[s],a[j])]
        j+=1
        if j==n: break
    return j, det if j==n==w else Q(0)
def rank(M):return eliminate(M)[0]
def det(M):return eliminate(M)[1]
def trans(M):return list(zip(*M))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mv(A,x):return [dot(r,x) for r in A]
def mm(A,B):return [mv(trans(B),r) for r in A]
def rownorm(A):return max(sum(map(abs,r)) for r in A)
def coeff_mat(S):
    keys=sorted(set().union(*(p.p for p in S)))
    return [[f.coef(k) for k in keys] for f in S]
def same_span(A,B,n,tag):
    ck(rank(coeff_mat(A))==rank(coeff_mat(B))==rank(coeff_mat(A+B))==n,tag)
lines=([[i*5+j for j in range(5)] for i in range(5)]
       +[[j*5+i for j in range(5)] for i in range(5)]
       +[[0,6,12,18,24],[4,8,12,16,20]])
def mom(x,n): return [sum(x[j]**n for j in line) for line in lines]
def full(half):return list(half)+[0]+[-a for a in reversed(half)]
def parts(a,d,c,f,b,e,g,h):return a+b+c,d+e+f,a+g-c,d+h-f
def cells(a,d,c,f,b,e,g,h):
    A,B,C,D=parts(a,d,c,f,b,e,g,h)
    return full([a,-(A+D)*Q(1,2),b,(-A+D)*Q(1,2),c,-(B+C)*Q(1,2),d,e,f,(-B+C)*Q(1,2),g,h])
def equations(a,d,c,f,b,e,g,h):
    A,B,C,D=parts(a,d,c,f,b,e,g,h)
    N=a*a+d*d
    return [c*c+f*f-N,b*b+e*e-N,g*g+h*h-N,
            2*(a*a+b*b+c*c)+A*A+D*D-4*N,
            2*(a*a+c*c+g*g)+B*B+C*C-4*N,
            A*A+B*B+C*C+D*D-2*N]
def odd():
    # Raw line matrix rank on 12 unconstrained odd cells, no manuscript basis.
    B=[full([int(i==j) for i in range(12)]) for j in range(12)]
    ck(rank([mom(x,1) for x in B])==4,"odd first-moment rank")
    x=cells(*X); ck(all(t==0 for t in mom(x,1)),"cell first moments")
    ck(rank(coeff_mat(list(map(P,x))))==8,"cell injectivity")
    m=mom(x,2); same_span([t-m[0] for t in m],equations(*X),6,"moment ideals")
    print("ODD: 12 - 4 = 8; direct second-moment equations and (2) span same 6-space")
def symmat(f,n):
    return [[f.coef(key(i,j))*(1 if i==j else Q(1,2)) for j in range(n)] for i in range(n)]
def subvar(p,j,x):  # exact specialization with other generators retained
    ans=P()
    for exp,c in p.p.items():
        e=list(exp); n=e[j]; e[j]=0
        ans+=P({tuple(e):c})*P(x)**n
    return ans
def detpoly(A):
    if len(A)==1: return A[0][0]
    return sum((-1)**i*x*detpoly([r[:i]+r[i+1:] for r in A[1:]]) for i,x in enumerate(A[0]))
def boundary():
    a,c,b,g=X[:4]
    count=0
    for j,u,y,z in product([1,-1],repeat=4):
        q=equations(a,j*I*a,c,j*u*I*c,b,j*y*I*b,g,j*z*I*g)
        F,G,J=q[3:]; AF=symmat(F,4); AG=symmat(G,4)
        M=[[2,1+u,1,-z],[1+u,2,1,u*z],[1,1,3,0],[-z,u*z,0,-1]]
        ck(AF==M and det(AF)==-20 and AG[2][2]==-1 and AG[3][3]==3,"sign matrix")
        ck(all(v==0 for v in q[:3]),"isotropic circles")
        if (u,y,z)==(1,1,1):
            ck(J==0,"uniform J")
            T=X[4]
            A=symmat(F+G,4); B=symmat(F-G,4)
            ck(A==[[4,0,0,0],[0,4,0,0],[0,0,2,0],[0,0,0,2]]
               and B==[[0,4,2,-2],[4,0,2,2],[2,2,4,0],[-2,2,0,-4]],"uniform matrices")
            ck(detpoly([[T*a+b for a,b in zip(r,s)] for r,s in zip(A,B)])
               ==64*(T*T-3*T+1)*(T*T+3*T+1),"uniform smooth pencil")
        count+=1
    ck(count==16,"sign count")
    for j,delta in product([I,-I],[1,-1]):
        q=equations(a,j*a,c,-j*c,b,j*delta*b,delta*b,j*b)
        r=2*(a*a+b*b+c*c)
        ck(q==[0,0,0,r,r,0],"conic restriction")
    print("BOUNDARY: all 16 determinant/rank obstructions, both smooth pencils, four conics")
def HKL(v,w,t):
    H=(v-1)*w*t*t+((v+1)*(w*w+v)+4*v*w)*t-v*(v-1)*w
    K=t*t+2*v*v+w*w+2
    L=t*t-t*v+t-v*w-2*v-w*w-w
    return H,K,L
def triple(v,w,t,s):
    H,K,L=HKL(v,w,t)
    _,Ks,Ls=HKL(v**-1,w**-1,t**-1)
    return [H,s*s*K+Ks,s*s*L+Ls]
def resultant(p,q): # high-to-low univariate coefficients
    u,v=len(p)-1,len(q)-1
    M=([[0]*i+p+[0]*(v-1-i) for i in range(v)]
       +[[0]*i+q+[0]*(u-1-i) for i in range(u)])
    return det(M)
def rem(p,q):
    p=list(map(Q,p))
    while len(p)>=len(q):
        k=qdiv(p[0], q[0])
        for i,c in enumerate(q):p[i]-=k*c
        while p and not p[0]:p.pop(0)
    return p
def torus():
    v,w,t,s=X[:4]; H,K,L=HKL(v,w,t)
    coords=[]
    for k in [P(1),v,w,t]:
        coords.extend([pdiv(k+(s*k)**-1,2),pdiv(k-(s*k)**-1,2*I)])
    q=equations(*coords); F,G,J=q[3:]
    ck(all(p==0 for p in q[:3]),"torus circles")
    ck([s*v*w*t*J,2*s*s*(F+G-J),-s*s*(F-G)]==triple(v,w,t,s),"Laurent identities")
    for k,(x,y) in zip([P(1),v,w,t],zip(coords[::2],coords[1::2])):
        ck(x+I*y==k and x*x+y*y==s**-1,"chart inverse")
    H0,K0,L0=HKL(Q(1),Q(-1),Q(2)); _,ks,ls=HKL(Q(1),Q(-1),Q(1,2))
    ck(H0==0 and K0*ls-L0*ks==Q(-45,2),"separating point")
    A=(v-1)*w; B=(v+1)*(w*w+v)+4*v*w; C=-v*A
    N=w*w+2*v*v+2
    ck(H==A*t*t+B*t+C and K==t*t+N,"t coefficients")
    # primitivity of H, and nonsquare discriminant over Qbar at v=2
    ck(subvar(B,0,1)==2*(w+1)**2 and subvar(B,1,0)==v*(v+1),"primitive")
    D=(3*w*w+8*w+6)**2+8*w*w
    ck(HKL(2,w,t)[0]==w*t*t+(3*w*w+8*w+6)*t-2*w and
       D==(3*w*w+8*w+6)**2-4*w*(-2*w),"special discriminant")
    # Discriminants for the two quadratic factors, written in Q[sqrt(-2)]
    # (8 +/- 2 sqrt(-2))^2 - 72 = -16 +/- 32 sqrt(-2).
    dx=D.deriv(1)
    def coeff_w(p,n):return [p.coef(key(*([1]*i))) for i in range(n,-1,-1)]
    l,m=coeff_w(D,4),coeff_w(dx,3)
    while m:l,m=m,rem(l,m)
    ck(len(l)==1 and l[0]!=0,"squarefree special discriminant")
    U=-2*(v*v+1)*(w**4+(2*v*v+2)*w*w+v*v)
    _,ks,_=HKL(v**-1,w**-1,t**-1)
    ck(ks*v*v*w*w*t*t==v*v*w*w+t*t*(2*w*w+v*v+2*v*v*w*w),"reciprocal clearing")
    ck(U==v*v*w*w-N*(2*w*w+v*v+2*v*v*w*w),"reciprocal remainder")
    for aa,bb in product([I,-I],repeat=2):
        hh=HKL(aa,w,bb*w)[0]
        ck(hh.coef(key(1,1))==4*(aa*bb).coef(Z) and hh.coef(key(1,1))!=0,"vertical exception")
    R=(C-A*N)**2+N*B*B
    # Evaluating multivariate polynomial at v=2, keeping w symbolic
    def at2(f):
        return sum(c*2**e[0]*w**e[1] for e,c in f.p.items())
    p=[-10,0,-100,0,-40]; q=[10,48,214,576,1180,960,360]
    def pol(l):return sum(a*w**(len(l)-1-j) for j,a in enumerate(l))
    ck(at2(U)==pol(p) and at2(R)==pol(q),"special elimination")
    res=resultant(p,q); ck(res==53084160000000000,"Sylvester resultant")
    rr=[]; l,m=q,p
    while m:
        r=rem(l,m)
        if r: rr.append([qdiv(i, r[0]) for i in r])
        l,m=m,r
    ck(rr==[[1,0,8,-1],[1,Q(1,2),2],[1,0],[1]],"Euclidean remainders")
    print("TORUS: exact Laurent identities, exceptional fibres, resultant",res)
def supports():
    a,d,c,f=X[:4]
    N=a*a+d*d; circ=c*c+f*f-N
    for k in [0,1]:
        w,e,g,h=((-a,-d,-a,-d),(-c,-f,c,f))[k]
        q=equations(a,d,c,f,w,e,g,h)
        b=((4*a*a+2*c*c),(2*a*a+4*c*c))[k]-3*N
        same_span(q,[circ,b],2,"collision quartic ideals")
        D,E=symmat(circ,4),symmat(b,4)
        ck(all(m[i][j]==0 for m in [D,E] for i,j in combinations(range(4),2))
           and len(set(qdiv(E[i][i], D[i][i]) for i in range(4)))==4,"collision pencil")
    linespaces=[]
    for k in [0,1]:
        pair=((-a,-d,c,f),(-c,-f,-a,-d))[k]
        q=equations(a,d,c,f,*pair)
        same_span(q,[circ,c*c-d*d],2,"line ideal restriction")
        for sig,tau in product([1,-1],repeat=2):
            C=sig*d; F=tau*a
            w,e,g,h=((-a,-d,C,F),(-C,-F,-a,-d))[k]
            y=[a,d,C,F,w,e,g,h]
            ck(all(q==0 for q in equations(*y)),"line inclusion")
            D=[[p.coef(key(j)) for p in y] for j in range(2)]
            ck(rank(D)==2 and all(rank(D+B)>2 for B in linespaces),"distinct line ideals")
            linespaces.append(D)
    # All jet coordinates symbolic in free s. Test derivative TABLE, not just annihilation.
    s=X[3]
    for v0,j,g in [(I,1,I),(-I,-1,-I)]:
        pp=[([v0,P(-1),v0],[-2,-3*g,1]),
            ([v0,-v0,P(-1)],[-2*g,-g,3])]
        for k,(pt,D) in enumerate(pp):
            ck(all(p==0 for p in triple(*[t+eps*d for t,d in zip(pt,D)],s)),"jet identities")
            ck(any(P(d)!=0 for d in D),"transverse")
            # Conversion back to cell-coordinate chart on generic line, including conjugates.
            coords=[]
            for z in [P(1)]+pt: coords.extend([pdiv(z+(s*z)**-1,2),pdiv(z-(s*z)**-1,2*I)])
            u1,u2,v1,v2,w1,w2,t1,t2=coords
            ck(v1==-j*u2 and v2==j*u1 and
               (w1,w2,t1,t2)==((-u1,-u2,v1,v2),(-v1,-v2,-u1,-u2))[k],"quarter-turn identification")
            hrows=([[-2,-2*g,2],[4*g,-2,2*g],[-1-g,1-g,1+g]] if k==0 else
                   [[-2,-2,-2*g],[4*g,-2*g,-2],[-1+g,-1+g,-1-g]])
            factors=[1,s*s-1,s*s+(-1 if k==0 else 1)*g]
            for n in range(3):
                vlist=pt[:]; vlist[n]=vlist[n]+eps
                got=triple(*vlist,s)
                ck(all(a==eps*f*r[n] for a,r,f in zip(got,hrows,factors)),"jet derivative table")
    ck(sum(n*d*m for n,d,m in [(1,28,1),(2,4,1),(4,2,1),(2,4,1),(4,1,1),(4,1,2)])==64,
       "degree budget")
    print("SUPPORTS: two collision pencils, 8 distinct lines, all four generic first jets")
# PDF [1], Appendix A: compare its six printed moment quadrics in its OWN basis.
Y0=rows("""
2 -2 2 2 0 0 0 0 2 -2 -2 0 0 0 0 2 2 0
4 -4 0 8 -8 -4 0 -8 2 -4 -8 4 4 -4 8 4 8 0
2 -4 4 6 -2 -2 2 -4 2 -4 -6 2 2 -2 4 2 6 -2
2 0 -2 0 -2 0 -2 0 0 0 0 0 0 0 0 2 0 2
0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 2 0 0
2 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0""")
Y1=rows("""
0 0 0 2 0 0 0 0 -2 -2 2 -2 -2 2 -2 -2 2 -2
-4 8 -8 8 -8 -8 8 -16 2 2 2 6 0 -2 6 2 -6 6
-2 2 -4 6 -4 -4 4 -8 0 2 -2 4 0 -2 4 0 -4 4
0 2 0 0 0 0 0 0 0 -2 4 -2 -2 2 -2 0 2 -2
0 0 0 0 0 0 0 0 -2 -2 2 -2 -2 2 -2 -2 2 0
0 0 0 0 0 0 0 0 0 2 -2 2 0 -2 2 0 -2 0""")
def y_cells(z):
    a,b,c,d,e,f,g,h=z
    return full([h,-g,f,e,-e-f+g-h,-d,-c,b,-a,a-b+c+d,a-b+c+2*d-e-f+g-2*h,-a+c+e+g])
def younso():
    z=X; y=y_cells(z)
    a,d,c,f,b,e,g,h=[y[i] for i in [0,6,4,8,2,7,10,11]]
    ck(cells(a,d,c,f,b,e,g,h)==y and [-f,e,-d,-y[5],y[3],b,-y[1],a]==z,"citation inverse")
    mon=[u*v for i,u in enumerate(z) for v in z[i:]]
    form=[dot(A+B,mon) for A,B in zip(Y0,Y1)]
    same_span(form,equations(a,d,c,f,b,e,g,h),6,"citation six forms")
    # Normalized rows of [1], Appendix B. Table verification is NOT exhaustion.
    points=rows("""
1 1 1 -1 -1 -1 0 1
1 -1 -1 -1 1 -1 0 -1
1 1 1 0 0 -1 1 1
1 1 -1 0 0 1 1 -1
1 1 1 0 0 1 -1 -1
1 -1 -1 0 0 1 1 1
1 1 1 -1 1 1 0 -1
1 1 -1 1 1 -1 0 1
1 -1 -1 -1 0 -1 1 1
1 1 -1 0 1 1 0 -1
1 1 1 -1 0 1 1 -1
1 1 1 0 1 -1 0 1
1 1 1 0 -1 1 0 1
1 1 -1 1 0 -1 1 1
1 1 1 -1 0 -1 -1 -1
1 -1 -1 0 1 1 0 -1
0 1 1 0 0 0 -1 0
1 1 0 0 1 0 0 -1
0 1 1 0 -1 0 0 0
0 0 1 0 0 1 0 0
1 1 0 0 0 0 1 1
1 0 0 0 0 -1 0 1
0 0 1 -1 0 -1 0 0
1 0 0 -1 0 1 0 -1""")
    ck(len(set(tuple(x) for x in points))==24 and
       all(next(i for i in z if i)==1 for z in points),"citation table distinct")
    for z in points:
        y=y_cells(z)
        ck(set(y)=={-1,0,1} and set(mom(y,1))=={0}
           and len(set(mom(y,2)))==1,"citation cell count")
    print("YOUNSO: coordinate inverses, rank 6+6->6 in Q^36, 24 printed arrays verified; descent external")
MID=[Q(v,10**8) for v in (59103509,110144338,-121575693,-29057715,-71469583,102552907)]
B0=[[qdiv(a, 1000) for a in r] for r in rows("""
195 -480 -74 257 56 -145
349 257 39 -138 -30 78
77 -453 46 10 -5 -80
-322 174 -191 -42 20 333
192 -23 -199 58 -249 245
134 -16 349 41 -174 171""")]
even_vec=rows("""
0 -1 0 1 0 0 0 0 0 0 0 0 0
1/2 1/2 -1 0 0 -1/2 -1/2 1 0 0 0 0 0
1 0 0 0 -1 0 -1 0 1 0 0 0 0
0 0 0 0 0 -1 0 0 0 1 0 0 0
1/2 -1/2 0 0 0 1/2 -1/2 0 0 0 -1 1 0
1/4 3/4 -1/2 0 -1/2 3/4 -3/4 0 0 0 -1/2 0 1""")
def even(r):return r+r[-2::-1]
def box():
    rad=Q(1,10**6); a,d=Q(1),Q(3,4); S=equations(a,d,*X[:6])
    df=[[q.deriv(i) for i in range(6)] for q in S]
    mid=MID
    rho=max(abs(v) for v in mv(B0,[f.val(mid) for f in S]))
    J=[[f.val(mid) for f in row] for row in df]
    net=mm(B0,J); E=rownorm([[int(i==k)-v for i,v in enumerate(row)] for k,row in enumerate(net)])
    b=rownorm(B0)
    hess=[sum(abs(f.deriv(j).val(mid)) for f in r for j in range(6)) for r in df]
    h=max(hess); lip=E+b*h*rad
    ck(rho<Q(4,10**9) and E<Q(7,1000) and b<Q(121,100) and h==32,"box constants")
    ck(lip<Q(1,100) and rho+lip*rad<rad and det(B0)!=0,"contraction/invariance")
    A=cells(a,d,*X[:6]); C=list(map(P,A)); Y=[f.val(mid) for f in C]
    step=max(sum(abs(f.coef(key(i))) for i in range(6)) for f in C)
    gap=min(abs(p-q) for p,q in combinations(Y,2))
    minshift=min(Y)+2-step*rad
    ck(gap==Q(2552907,10**8) and step<=Q(5,2) and gap-2*step*rad>Q(1,40)
       and minshift>0,"spacing/positivity")
    # All 12 squared-line deviations are CONSTANT linear combinations of S
    target=Q(185,8)
    centered=[v-target for v in mom([f+2 for f in C],2)]
    first=mom([f+2 for f in C],1)
    ck(all(z==10 for z in first),"translated sum")
    same_span(S,centered,6,"translated square sum")
    print("BOX: residual",rho,"; defect",E,"; B norm",b,"; Hessian sums",hess)
    print("BOX: L <=",lip,"; invariance <=",rho+lip*rad,"; gap >=",gap-2*step*rad,
          "; positive lower bound",minshift,"; true entry coefficient bound",step)
    print("MOMENTS: twelve pairs exactly (10,185/8), modulo the slice equations")
def minor():
    a,d=Q(1),Q(3,4); m=cells(a,d,*MID)
    B=[even(r) for r in even_vec]
    ck(rank(even_vec)==6 and all(set(mom(r,1))=={0} for r in B),"even first moments")
    E=[int(i==j) for i in range(13) for j in range(13)]
    ck(rank([mom(even(E[i*13:i*13+13]),1) for i in range(13)])==7,"even equation rank")
    M=[[sum(2*m[k]*r[k] for k in lines[i]) for r in B[:4]] for i in (0,1,5,6)]
    ck(M==rows("""
1.34817138 2.906831935 0.81792982 0
0 -0.703586645 0.70288676 -0.61146184
0 1.627567655 3.18207018 3.12173246
0.75055632 -1.274681925 -3.70288676 0"""),"even minor entries")
    D=det(M); err=24*((4+Q(25,10**6))**4-4**4)
    ck(Q('-22.881')<D<Q('-22.880') and max(abs(c) for r in M for c in r)<4 and
       max(abs(c) for r in B for c in r)<=1 and err<Q('0.16') and D+err<0,"even determinant")
    print("EVEN: dimensions 13-7=6; det =", D, "; rigorous error <=",err)
def pentagon():
    # Exact polynomial checks supplement (not replace) the frame argument.
    z,u=X[:2]
    ck((z-1)*(z**4+z**3+z*z+z+1)==z**5-1,"5th roots")
    s=z+z**-1
    ck(z*z*(s*s+s-1)==z**4+z**3+z*z+z+1,"cyclotomic multiplier")
    def twice_cos(j):return u*z**j+(u*z**j)**-1
    ck(all(twice_cos(j+1)+twice_cos(j-1)==s*twice_cos(j) for j in range(5)),"pentagon recurrence")
    ck(2*2<5<3*3,"irrational multiplier discriminant")
    print("FRAME: cyclotomic multiplier x^2+x-1; exact recurrence in Laurent ring")
AUDITS=[odd,boundary,torus,supports,younso,box,minor,pentagon]

# Mutation table. Only the implementation above this marker is mutated.
MARKER="# Mutation table."
MUTANTS=[
("odd", "b,(-A+D)*Q(1,2)", "b,(-A-D)*Q(1,2)","cell first moments"),
("odd", "B*B+C*C-4*N", "B*B+C*C-3*N","moment ideals"),
("odd", "D*D-2*N]", "D*D-3*N]","moment ideals"),
("boundary", "2,1+u,1,-z", "2,1-u,1,-z","sign matrix"),
("boundary", "det(AF)==-20", "det(AF)==-21","sign matrix"),
("boundary", "T*T-3*T+1", "T*T-2*T+1","uniform smooth pencil"),
("boundary", "delta*b,j*b)", "delta*b,-j*b)","conic restriction"),
("torus", "+4*v*w)*t-v", "+3*v*w)*t-v","Laurent identities"),
("torus", "K=t*t+2*v*v", "K=t*t+3*v*v","Laurent identities"),
("torus", "t-v*w-2*v-w*w-w", "t+v*w-2*v-w*w-w","Laurent identities"),
("torus", "4*(aa*bb).coef(Z)", "3*(aa*bb).coef(Z)","vertical exception"),
("torus", "C-A*N)**2+N*B*B", "C-A*N)**2-N*B*B","special elimination"),
("torus", "53084160000000000", "53084160000000001","Sylvester resultant"),
("supports", "((4*a*a+2*c*c)", "((3*a*a+2*c*c)","collision quartic ideals"),
("supports", "circ,c*c-d*d", "circ,c*c+d*d","line ideal restriction"),
("supports", "-2,-3*g,1", "-2,-2*g,1","jet identities"),
("supports", "-2*g,-g,3", "-2*g,g,3","jet identities"),
("supports", "[-1+g,-1+g,-1-g]", "[-1+g,-1-g,-1-g]","jet derivative table"),
("supports", "(4,1,2)])", "(4,1,1)])","degree budget"),
("younso", "a-b+c+2*d-e-f+g-2*h", "a-b+c+2*d-e-f+g-h","citation inverse"),
("younso", "2 -2 2 2 0 0 0 0 2 -2", "3 -2 2 2 0 0 0 0 2 -2","citation six forms"),
("younso", "1 1 1 -1 -1 -1 0 1\n", "1 1 1 -1 -1 -1 0 2\n","citation cell count"),
("box", "59103509,110144338", "59103599,110144338","box constants"),
("box", "195 -480 -74", "205 -480 -74","box constants"),
("box", "target=Q(185,8)", "target=Q(184,8)","translated square sum"),
("box", "gap-2*step*rad>Q(1,40)", "gap-2*step*rad>Q(1,39)","spacing/positivity"),
("minor", "0 -1 0 1 0 0 0 0 0 0 0 0 0", "0 -1 0 -1 0 0 0 0 0 0 0 0 0","even first moments"),
("minor", "for i in (0,1,5,6)", "for i in (0,1,5,7)","even minor entries"),
("minor", "err=24*((4+", "err=30*((4+","even determinant"),
("pentagon", "s=z+z**-1", "s=z-z**-1","cyclotomic multiplier"),
("pentagon", "u*z**j+(u*z**j)**-1", "u*z**(2*j)+(u*z**(2*j))**-1","pentagon recurrence"),
]
def audit():
    for f in AUDITS:f()
    print("PASS: all eight named exact audit groups")
def mutants():
    raw=open(os.path.abspath(__file__),"rb").read()
    ck(b'\r' not in raw,"expected LF")
    src=raw.decode("utf-8")
    ast.parse(src,feature_version=(3,9))
    h,t=src.split(MARKER,1)
    with tempfile.TemporaryDirectory() as tmp:
        for idx,(group,old,new,why) in enumerate(MUTANTS,1):
            ck(h.count(old)==1,"mutant anchor not unique: "+old)
            q=os.path.join(tmp,"mutant_%02d.py"%idx)
            open(q,"wb").write((h.replace(old,new,1)+MARKER+t).encode("utf-8"))
            r=subprocess.run([sys.executable,"-I",q,"--section",group],capture_output=True,text=True)
            ck(r.returncode==2 and r.stderr.strip()=="FAIL: "+why,
               "survived or wrong diagnostic: %02d %s: %s"%(idx,group,r.stderr))
            print("KILLED %02d %-9s %s"%(idx,group,why))
    print("MUTATION: %d/%d physical valid-source mutants killed"%(len(MUTANTS),len(MUTANTS)))
if __name__=="__main__":
    try:
        args=sys.argv[1:]
        if not args:audit()
        elif args==["--mutate"]:audit();mutants()
        elif len(args)==2 and args[0]=="--section" and args[1] in [f.__name__ for f in AUDITS]:
            next(f for f in AUDITS if f.__name__==args[1])()
        else: raise SystemExit("usage: verifier.py [--mutate]")
    except Failed as exc:
        print("FAIL:",exc,file=sys.stderr);sys.exit(2)
