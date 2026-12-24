import sys, subprocess, os
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path

def need(ok, msg):
    if not ok: raise ArithmeticError(msg)

def inv(x):
    return x.inv() if hasattr(x,"inv") else Q(1,x)

def dv(x,y):
    return x*inv(y)

# Four coefficients on 1, sqrt(2), sqrt(5), sqrt(10).
class K:
    def __init__(self,*c):
        self.c=tuple(map(Q,c))+(Q(0),)*(4-len(c))
    def __add__(self,b):
        if isinstance(b,T): return NotImplemented
        if not isinstance(b,K): b=K(b)
        return K(*[x+y for x,y in zip(self.c,b.c)])
    __radd__=__add__
    def __neg__(self): return K(*[-v for v in self.c])
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return b+(-self)
    def __mul__(self,b):
        if isinstance(b,T): return NotImplemented
        if not isinstance(b,K): b=K(b)
        v=[0]*4
        for i in range(4):
            for j in range(4):
                v[i^j]+=self.c[i]*b.c[j]*(2 if i&j&1 else 1)*(5 if i&j&2 else 1)
        return K(*v)
    __rmul__=__mul__
    def __pow__(self,n):
        if n==0:return K(1)
        w=self**(n//2)
        return w*w*(self if n%2 else 1)
    def inv(self):
        a,b,c,d=self.c
        k=K(a,-b,c,-d)*K(a,b,-c,-d)*K(a,-b,-c,d)
        h=(k*self).c
        need(h[0]!=0 and not any(h[1:]),"field inverse")
        return k*Q(1,h[0])
    def __eq__(self,b):
        if not isinstance(b,K):b=K(b)
        return self.c==b.c

# Taylor coefficients through degree three about the specified center.
class T:
    def __init__(self,*a): self.a=tuple(a)+(0,)*(4-len(a))
    def __add__(self,y):
        if not isinstance(y,T):y=T(y)
        return T(*[a+b for a,b in zip(self.a,y.a)])
    __radd__=__add__
    def __neg__(self):return T(*[-v for v in self.a])
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return y+(-self)
    def __mul__(self,y):
        if not isinstance(y,T):y=T(y)
        return T(*[sum(self.a[i]*y.a[n-i] for i in range(n+1)) for n in range(4)])
    __rmul__=__mul__
    def __pow__(self,n):
        if n==0: return T(1)
        a=self**(n//2)
        return a*a*(self if n%2 else 1)
    def inv(self):
        r=[inv(self.a[0])]
        for n in range(1,4): r.append(-r[0]*sum(self.a[i]*r[n-i] for i in range(1,n+1)))
        return T(*r)
    def d(self):return T(self.a[1],2*self.a[2],3*self.a[3])
    def v(self):return self.a[0]

def U(z):return dv(z*(z-2),3) #@k05
def V(z):return dv(4*z*(z-3)**2,27*(z+6)) #@k06
def pp(z):return dv(z*(2*z*z+3*z-18),(z-3)*(z-2)*(z+6)) #@k07
def bb(z):return dv(z*(3*z**4+14*z**3-48*z*z-216*z+432),4*(z-3)**2*(z-2)*(z+6)**2) #@k08
def JJ(z):return dv(-z*z*(z-6),6*(z-3)*(z*z+4*z-3)) #@k09
def FF(z):return dv((z+6)*(2*z-3),6*(z*z+4*z-3)) #@k10
def zz(x):return dv(18*x,x*x+3*x+9) #@k12
def rr(x):return dv(x*x+3*x+9,x*x-3*x+9) #@k13
def aa(x):return dv(27,x**3+27) #@k14
P2=[(3,0,1),(0,3,1),(2,2,-1),(1,1,-9)] #@k15
P5=[(6,0,1),(0,6,1),(5,5,-1),(5,2,-20),(2,5,-20),(4,4,10), #@k16
    (4,1,-180),(1,4,-180),(3,3,-385),(2,2,810),(1,1,-6561)] #@k17
def phi(P,x,y):
    return sum(c*x**i*y**j for i,j,c in P)
def source_gate():
    x=Q(-27,8); t=Q(2,135); d=1-x*t; e=dv(27*t,d**3) #@k01 #@k02
    h=1+dv(2*e,9*(1-e)); hp=dv(2,9*(1-e)**2)
    upper=dv((5+24*x*t*inv(d))*h+24*e*(1+3*x*t*inv(d))*hp,d)
    need(0<e<1 and 5+24*x*t*inv(d)>0 and 0<upper<8,"literal source bound")
    lower=dv(3*(5*Q(12,5)+4*Q(15,4)),2*Q(22,7))
    need(Q(12,5)**2<6 and Q(15,4)**2<15 and lower>12,"right side bound")
    need(x+6==Q(21,8) and 27*4*t==Q(8,5),"first coefficient and column")
    need((1+Q(1,5))**3>27*4*t and Q(11,5)**2<5,"radius and continuation")
def horn():
    def c(j,l):
        if min(j,l)<0:return 0
        n=j+l
        return Q(factorial(j+3*l)*comb(2*n,n),factorial(j)*factorial(l)**3*4**n)
    for j in range(8):
        for l in range(8):
            n=j+l
            p=j*n*c(j,l)-(n-Q(1,2))*(j+3*l)*c(j-1,l) #@k03
            q=2*l*(n-Q(3,2))*c(j-2,l)+2*l*(2*l-j+1)*c(j-1,l)-12*j*(j+3*l-2)*c(j,l-1) #@k04
            need(p==q==0,"coefficient PDE")
def span(rows, f):
    piv=[]
    for i,row in enumerate(rows+[f]):
        g=list(row)
        for k,b in piv:
            c=g[k]
            if c:g=[x-c*y for x,y in zip(g,b)]
        j=next((j for j,x in enumerate(g) if x),None)
        if i==len(rows): return j is None
        if j is None: return False
        piv.append((j,[dv(v,g[j]) for v in g]))
def pcheck():
    points=[(m,k) for m in range(4) for k in range(4-m)]
    # Values on this triangular grid encode every polynomial of total degree <=3.
    for it in range(7,53):
        z=T(Q(it),1); u=U(z); v=V(z)
        A=dv(z*u.d(),u); B=dv(z*v.d(),v); p=pp(z); b=bb(z)
        J=JJ(z);F=FF(z)
        lam=dv(-(2*z**5+13*z**4-16*z**3-81*z*z+108),(z-3)*(z-2)*(z+6)*(z*z+4*z-3)) #@k11
        rows=[[] for _ in range(6)]; h=[]; s=[]
        for m,k in points:
            n=m+k
            ps0=m*n; ps1=-u*(n+Q(1,2))*(m+3*k+1)
            qa=2*u*u*k*(n+Q(1,2)); qb=2*u*k*(2*k-m); qc=-12*v*m*(m+3*k+1)
            P=ps0+ps1; Qq=qa+qb+qc
            for col,val in zip(rows,[P,Qq,m*P+ps1,k*P,m*Qq+2*qa+qb,k*Qq+qc]):
                col.append(val.v())
            D=A*m+B*k
            D2=z*D.d()+D*D
            D3=z*D2.d()+D*D2
            H=n-J-F*D
            h.append((z*H.d()+D*H-lam*H).v())
            s.append((D3+3*p*D2+(z*p.d()+2*p*p+4*b)*D+2*z*b.d()+4*p*b).v())
        need(span(rows[:2],h) and span(rows,s),"pullback differential rank")
def gauge():
    for n in range(7,19):
        x=T(Q(n),1); a=aa(x); r=rr(x); z=zz(x)
        k=dv(z,z.d()); l=dv(r.d(),2*r)
        k1=k*k.d()+pp(z)*k
        c1=k*k*(a.d().d()+2*l*a.d()+dv(a.d()**2*(2*a-1),a*(1-a)))+k1*a.d()
        c0=k*k*(l.d()+l*l+dv(2*a.d()**2,9*a*(1-a)))+k1*l+bb(z)
        need(c1.v()==c0.v()==0,"hypergeometric gauge")
def mul(a,b,n):
    return [sum(a[j]*b[i-j] for j in range(max(0,i-len(b)+1),min(i+1,len(a)))) for i in range(n+1)]
def polmod():
    for d,P in [(2,P2),(5,P5)]:
        h=max(i+d*j for i,j,c in P); M=h//3; N=2*M+2
        need(h==max(d*i+j for i,j,c in P) and all((i-j)%3==0 for i,j,c in P),"cusp invariant")
        def series(k):
            a=[1]+[0]*N
            for j in range(1,N//k+1):
                if j%3==0:continue
                for _ in range(4):
                    for i in range(N,j*k-1,-1):a[i]-=a[i-j*k]
            return a
        x=series(1);y=series(d)
        xx=[[1]];yy=[[1]]
        for j in range(d+1):
            xx.append(mul(xx[-1],x,N)); yy.append(mul(yy[-1],y,N))
        f=[0]*(N+1)
        for i,j,c in P:
            s=(h-i-d*j)//3
            terms=mul(xx[i],yy[j],N-s)
            for k,v in enumerate(terms):f[s+k]+=c*v
        need(not any(f),"modular polynomial polar certificate")
polys=[[81,-486,387,-54,1],[81,-162,-153,-18,1],[81,81,9,9,1], #@k18
       [6561,26244,-7290,16767,-5103,1863,-90,36,1]]
def ev(p,x):
    v=0
    for a in p[::-1]:v=v*x+a
    return v
def det(mat):
    a=[r[:] for r in mat]; sign=1; prev=1
    for j in range(len(a)-1):
        t=next((i for i in range(j,len(a)) if a[i][j]),None)
        if t is None:return 0
        if t!=j:a[t],a[j]=a[j],a[t];sign=-sign
        pivot=a[j][j]
        for i in range(j+1,len(a)):
            for k in range(j+1,len(a)):
                num=pivot*a[i][k]-a[i][j]*a[j][k]
                need(num%prev==0,"Bareiss division")
                a[i][k]=num//prev
        prev=pivot
    return sign*a[-1][-1]
def resultant():
    for x in range(1,38):
        f=[0]*4;g=[0]*7
        for i,j,c in P2:f[3-j]+=c*x**i
        for i,j,c in P5:g[6-j]+=c*9**i*x**(6-i)
        a=[[0]*s+f+[0]*(5-s) for s in range(6)]
        a+=[[0]*s+g+[0]*(2-s) for s in range(3)]
        v=[ev(p,x) for p in polys]
        need(det(a)==v[0]*(v[1]*v[2]*v[3])**2,"CM resultant")
    for i,p in enumerate(polys):
        c=[sum(p[j]*comb(j,k)*40**(j-k) for j in range(k,len(p))) for k in range(len(p))]
        need(all(j>0 for j in c[1:]) and ((c[0]<0)==(i==0)),"isolation")
    expmin=sum(Q(15,4)**j*Q(1,factorial(j)) for j in range(13))
    need(expmin>42 and 42*(1-Q(4,42**3-1))>40,"eta lower bound")
def pcommon(f,g):
    def norm(p):
        while p and p[-1]==0:p.pop()
        return p
    f=norm(f[:]); g=norm(g[:])
    while g:
        while len(f)>=len(g):
            k=len(f)-len(g); d=dv(f[-1],g[-1])
            for j,v in enumerate(g): f[j+k]-=d*v
            norm(f)
        f,g=g,f
    return [dv(v,f[-1]) for v in f]
def jetphi(P,x,y):
    ax=phi(P,T(x,1),T(y))
    ay=phi(P,T(x),T(y,1))
    dy=-dv(ax.a[1],ay.a[1])
    along=phi(P,T(x,1),T(y,dy))
    ddy=-dv(2*along.a[2],ay.a[1]) #@k21
    H=dv(x*dy,y)
    L=1+dv(x*ddy,dy)-H
    return H,L
def cm():
    r2=K(0,1);r5=K(0,0,1)
    x=Q(3,2)*(3+r5)*(3+2*r2); u=dv(9,x) #@k19
    y=2-dv(11*x,3)+dv(16*x*x,9)-dv(x**3,27) #@k20
    need(ev(polys[0],x)==0,"CM root")
    f=[K(0) for _ in range(4)];g=[K(0) for _ in range(7)]
    for i,j,c in P2:f[j]+=c*x**i
    for i,j,c in P5:g[j]+=c*u**i
    need(pcommon(f,g)==[-y,1],"CM midpoint gcd")
    d5,l5=jetphi(P5,u,y); d2,l2=jetphi(P2,y,x)
    need(d5*d2==1,"CM first derivative")
    e=-1-l5-d5*l2-2*(aa(x)-aa(u)) #@k22
    need(e==dv(-30+25*r2+4*r5,30),"CM E2-star")
    z=zz(x); zj=zz(T(x,1)); R=rr(x); R1=rr(T(x,1)).d().v(); k=dv(z,zj.d().v())
    need(z==1-dv(r2*r5,5) and U(z)==Q(-1,5) and V(z)==Q(8,135),"CM curve point")
    c=(5+24*JJ(z))*R+24*FF(z)*k*R1-dv(12*FF(z)*k*R*(e+4*aa(x)-1),x) #@k23
    a=-dv(36*FF(z)*k*R,x*r2*r5) #@k24
    need(c==0 and a==Q(3,2)*(5*r2+4*r5),"CM cancellation")
def go(g):
    gates={"source":source_gate,"horn":horn,"pde":pcheck,"gauge":gauge,
           "phi":polmod,"result":resultant,"cm":cm}
    if g=="all":
        for f in gates.values(): f()
    else:gates[g]()

MUT=[["k01","-27","-25","source","first coefficient and column"],["k02","2,135","2,137","source","first coefficient and column"],["k03","Q(1,2)","Q(1,3)","horn","coefficient PDE"],["k04","-12*j","-11*j","horn","coefficient PDE"],["k05","z-2","z-1","pde","pullback differential rank"],["k06","4*z","5*z","pde","pullback differential rank"],["k07","3*z-18","3*z-17","pde","pullback differential rank"],["k08","+432","+431","pde","pullback differential rank"],["k09","z-6","z-5","pde","pullback differential rank"],["k10","2*z-3","2*z-4","pde","pullback differential rank"],["k11","+108","+109","pde","pullback differential rank"],["k12","18*x","19*x","gauge","hypergeometric gauge"],["k13","x*x-3*x","x*x-2*x","gauge","hypergeometric gauge"],["k14","x**3+27","x**3+26","gauge","hypergeometric gauge"],["k15","-9","-8","phi","modular polynomial polar certificate"],["k16","-20","-21","phi","modular polynomial polar certificate"],["k17","-6561","-6560","phi","modular polynomial polar certificate"],["k18","387","386","result","CM resultant"],["k19","3+2*r2","3-2*r2","cm","CM E2-star"],["k20","11*x","12*x","cm","CM midpoint gcd"],["k21","2*along","3*along","cm","CM E2-star"],["k22","-1-l5","-2-l5","cm","CM E2-star"],["k23","5+24","6+24","cm","CM cancellation"],["k24","36*FF","35*FF","cm","CM cancellation"]]
def child(src, mode, gate):
    cmd=[sys.executable,"-B","-S"]+(["-O"] if mode else [])+["-","--check",gate]
    return subprocess.run(cmd,input=src.encode("ascii"),stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                          timeout=120,check=False)
def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv)==3 and sys.argv[1]=="--check":
        try: go(sys.argv[2])
        except ArithmeticError as ex:
            print("REJECT "+str(ex))
            return 9
        print("KERNEL OK")
        return 0
    src=globals().get("_input_text")
    if src is None:src=Path(__file__).read_text(encoding="ascii")
    baseline=[]
    for mode in [0,1]:
        p=child(src,mode,"all")
        need(p.returncode==0 and not p.stderr and p.stdout=="KERNEL OK\n".encode(),"child baseline")
        baseline.append(p.stdout)
    need(baseline[0]==baseline[1],"dual baseline")
    for id_,old,new,gate,why in MUT:
        tag="#@"+id_
        need(src.count(tag)==1,"unique anchor "+id_)
        line=next(s for s in src.splitlines() if tag in s)
        need(old in line,"mutation payload "+id_)
        changed=src.replace(line,line.replace(old,new,1),1)
        for mode in [0,1]:
            p=child(changed,mode,gate)
            need(p.returncode==9 and not p.stderr and p.stdout==("REJECT "+why+"\n").encode(),
                 "mutation "+id_+" "+p.stdout.decode("ascii","replace"))
    print("GAP_FOUND: literal (5.7) LHS < 8 < 12 < RHS; (4.9) is a different target.")
    print("Corrected target: Horn, continuation, pullback ranks, gauge, polar bounds, CM chain and cancellation.")
    print("Physical mutants rejected via stdin in both modes: "+str(len(MUT))+"/"+str(len(MUT))+".")
    return 0
if __name__=="__main__":sys.exit(main())
