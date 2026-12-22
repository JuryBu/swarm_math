from fractions import Fraction as F
from math import gcd
from itertools import combinations
import ast, base64, hashlib, json, sys, zlib
from pathlib import Path
def norm(p):
 p={k:v for k,v in p.items() if v}
 if p:
  h=0
  for v in p.values(): h=gcd(h,v)
  if p[max(p)]<0: h=-h
  if h!=1:p={k:v//h for k,v in p.items()}
 return p
def add(a,b,weight=1,shift=0):
 p=dict(a)
 for m,c in b.items():
  k=m+shift;p[k]=p.get(k,0)+c*weight
  if not p[k]:del p[k]
 return p
def mul(a,b):
 p={}
 for m,c in a.items():p=add(p,b,c,m)
 return p
def scl(p,c):return {k:v*c for k,v in p.items() if v*c}
class Proof:
 def __init__(self,D,q):
  self.n=D-q+1
  V=[1<<(6*j) | (1<<36) for j in range(self.n)]
  T=[{} for k in range(q)]+[{v:1} for v in V]
  H=[{}]
  for k in range(1,D+1):
   R={0:3} if k==1 else {}
   for i in range(1,k):
    R=add(R,mul(H[i],H[k-i]),k-1);R=add(R,mul(T[i],H[k-i]),6);R=add(R,mul(T[i],T[k-i]),-3)
   R=add(R,T[k],-3)
   H.append(scl(R,F(1,2*k-1)))
  self.rows=[]
  for k in range(D+1,2*D+1):
   R={}
   for i in range(k-D,D+1):
    R=add(R,mul(H[i],H[k-i]),1-k);R=add(R,mul(T[i],H[k-i]),-6);R=add(R,mul(T[i],T[k-i]),3)
   den=1
   for c in R.values():den=den*c.denominator//gcd(den,c.denominator)
   self.rows.append(norm({m:int(v*den) for m,v in R.items()}))
 def lcm(self,x,y):
  # Six-bit lanes encode each exponent; total degree is stored above them.
  w=0;d=0
  for j in range(self.n):
   k=max((x>>(6*j))&63,(y>>(6*j))&63);w+=k<<(6*j);d+=k
  return w+(d<<36)

CERT = (
    b"c-qxkS+?US4BZePX7IF@oZA03`bxS2JHd`KRd>IScVeLlgoGrx-BQTmb{j$pw?BUZenkAUUs?W5@;inizX=}&fUmIl=t!CvW@RB<h(3lj+-CWfuUWoEV>1~W"
    b"M-DL>i%ABRBE+=g6(O-V7NW9TLM+B}hDI^>nT#S}31?^_&SW`@#8LPzZ3;1NVIi)k@&KH6`0E)(NR%GpB7~5ogu2jcND%!FH3&_YlvJ0)Np}c^W+io|&30?w"
    b"B@kSwsb+&-#rMoPIuOm!Y19q(99=MJ8Q><_R9EnUsU#T2mUZL<OyJo5O4tq4Ar6KG4L?`4)e#cL&6;@#w=*mt*t%!kaYr~9wvC-(+#?JO3KE7hjo3rMpsjya"
    b"hu@C?$iM*OJPZM<0sw~*9>xHbVS!-5H&A@*06ww04#I~*@rlKB5I+9=Q8=R({-<q#3aJLMSffmhOp|z@nP|31!|x;!41Q@OvWn)XveAXv5-RUWoad$vgrCMj"
    b"_uKG*Zf-`;wa`R_?J!16!6<RHJI-J<Xe9B`I;0N5@!9m>jtFqDNy4{pcLRW_^ddp&b~geTy%8I=!SKn2l4T}@5eA<UVjP4IGgzU)<aB|pa$RYg&M2@jQ(8Su"
    b"7PI9B10Wh43$7NgV1^{y9ulJ)jAu)d^}kgRzQ{^XItAc2m$GPdP>7m{E~c|6eprt6u$)Yr6`GL4Y!JdkleE{*A$#r4RkJNv*V2}D-KeudxhRg2d~=&H?&ysq"
    b"-?+5Uyyt4h8BBmM$ULhfc_u&U8;hmKBGzQ0POEgMwf3k}qi(h-{Hk`*2|v*0Mw{tnMw{KIcm#B4OQUV>SDO2fHuY%7Mr)`}Yu+`JHuq?!Mr)`}JL&nnkhb(_"
    b"=SDlzuZ?zgU*;*<p<NoSyS>p?hc~kq54$z$R-cVE7mOZNHC%DaX~d0U^VJhc-Ifi=v|_1Ri4PgVuyrXC=Y5#iAgg(+63Zs_APSve@R9u}*KSq>dg%0kMU><y"
    b"U8EW+7fqi|5hYx@9W1!T6r3pLBT8nzj5e1@BsDR`qMaFwQSKNh`MFplrqxKW=VJC*+ZsKrv}~`P!6Yiar;=nxZDz?byCco6%umum%^VIlK{cD4diOIKG{HMt"
    b"p64@K>!dVOE636>+w8l>y(n7hnC9kOl9P2+Nz=Eq(acY+SVK}~YV(FMuS#O-Ixuy8!4a;q7tVJ<N;2V}uouq4m|~_{4LxkUJ;x{Pgj20cB@zDuGvQO69h@YM"
    b"{{lBw0CCX@V8`lJK3X>Dfi~C)E=+{OWpYq5S13`l`4@>nW+_fd=9MoJgO2`OvertkQiG05Q0_v~Q#z0^E|<~b@)Z&w+sRZW?%*pVz^0nBR(%&~fKD<^1+GyD"
    b"GCiU2ggQh62J1x484i&!&MXMq<O~Z4nhAp=cElMP5EOF?BTU~J1)SMGOuL5zq-6^rFx>`<Zyf+cno|vmZ!g%!ZK-2DzD?p*6FmFjg}CN<o~dU^dy*Aw*|LD7"
    b"=`#b{s(Fr-D#<w~|0bGd%tbf*rYX4w5_!`q`|!#@S#erP85&)qVvM2?_C8u#7&kN$C7ZyS*=QOwJm7nF6^X%xTWWvQGSyU^uFD{jqS0_Zu~v%PK{>=P@Jz1M"
    b"^2oxA_~->%*cGRnEbeq^a?On6u_{`J-K^!|tUIW3P9|E|8Yx!Ywpo{B8LKu;a?8D+39}BFwbY`uTx=-5y4u=a^Uh6jHg`&#kgFPURLJBdZ+lo}Yg259hWB*T"
    b"PTUn~>rPq>@pls0FcjCkcWU35-3_ey;srNg2jk1rA!}>)P2sC*%UM>pRJ1-@OFX|XrrD?rCuW+pW4o|f9V5GxEwtV*^3qg9Me&IZeG!gieMOQS;&n-oA-uXO"
    b"%-xuJ(KNqYnlC6Ux~6*OO5XQBP*(Kp9OsgN{`Ym=WxgLeFunJSs)<&qW-*dwzZoV^<NZsjh!z{OQZq?1%jwzvGYwcH3|b@nJMu-eU((0>O!)6e7r|S(ymXW*"
    b"=kE(=?F7M6I~_>=iC7k8QH!!Wfx~y@u*kC-@0U_oG{#Yj#-GX15>)w*vtA_sMh3X+-T<CdslSo|?%W8qi{;!u<qMX)dmJoJwmSI}eqhD>r72pU=tFMc!*2X!"
    b"ncAn^z=zL-^8Q$Vmm3&y6<d1tE+g=ua(pB89uFb+=L?f|Y2IZ5dh(ffmD?psA!46qTC9e?NCbSV?<Z~gTqFTDTS(Z?*J*&Ry{tLR@=WG35zzHE9rCa>&k=#b"
    b"S0vbVok75PLy1lFFa)Sd0ucLRKLC*SAOVD__X7a=y8~;+;eXjYlEbmJf9{g_{w{3BQhg%BCw|%POVzhasLxg^LDt61=nr0^-}WZ|Vb_zabnP93zC6?04Z3*V"
    b"_rDB-jik&s7*3ZZ!q<jb=GE+uDn=(u?XgW8&Q^1FMw=qq1?r+CeOi^b)vG9FXkB@c0;4^(h^NT<J|hivW&DkjbZhx!ua3x(8h49d{FO`7ceBd+#D)PjmU;!u"
    b"aM78nK5|Q%gx%Sy@D90dhx%g(XY1k1rx|{ieS1_ERnAVv(6%0LEAO}EMh|=1GKS|1uVvB&#WW)o*T}oI7eyqM>UoGgQM(<B{;EWg6{k8=zhj#<9`^)%!rkBE"
    b"*&W^wxbspk`JLWwAAiD?SA5Z~_&VP7DmUKv>DAHgb6(mmu&K)x;1`(rm7v}Tl2w<_6DGTx!PKKaC)T=&nvD1UeT|xTg@d(fobUpb5X9Ct@c{9hM$j3YrI~S+"
    b"0?6tgc4K&zgpGl$je!FMUK}R7ID8o6bz!vI!n+Yxxr1F0E}gqU01qw)@%InRDb8*"
)


def need(value, label):
    if not value:
        raise ValueError(label)


def load_chains():
    return json.loads(zlib.decompress(base64.b85decode(CERT)).decode("ascii"))


def replay(q, w, trace):
    obj = Proof(q+w, q)
    basis = obj.rows[:]
    steps = 0
    for i, j, seq in trace:
        a, b = max(basis[i]), max(basis[j])
        ab = obj.lcm(a, b)
        need((ab >> 36) < 64 and 2*(q+w) < 64, "product fits exponent lanes")
        u, v = basis[i][a], basis[j][b]
        gcd0 = gcd(u, v)
        s = norm(add(add({}, basis[i], v//gcd0, ab-a), basis[j], -u//gcd0, ab-b))
        for index in seq:
            lead, t = max(s), max(basis[index])
            need(obj.lcm(lead, t) == lead, "replay divisibility")
            u, v = s[lead], basis[index][t]
            gg = gcd(u, v)
            s = norm(add(scl(s, v//gg), basis[index], -u//gg, lead-t))
            steps += 1
        need(s and all((m >> 36) == sum((m >> (6*k)) & 63 for k in range(obj.n)) for m in s), "monomial exponent carry")
        basis.append(s)
    need(basis[-1] == {0: 1}, "identity is not one")
    return len(trace), steps


def low(b, n):
    h = [F(0), 3*(1-b), 3-4*b*b]
    for i in range(3, n+1):
        c = sum(h[j]*h[i-j] for j in range(2,i-1))
        y = 6*(i-1) - 6*b*(i-2)
        h.append((y*h[i-1]+(i-1)*c)/(2*i-1))
    return h


def residual(P, T, k, source=1):
    def co(A, i):
        return A[i] if 0 <= i < len(A) else 0
    def prod(A, B):
        return sum(co(A,i)*co(B,k-i) for i in range(k+1))
    return (1-k)*prod(P,P)+co(P,k)-3*(k==1)*source-6*prod(T,P)+3*prod(T,T)-3*co(T,k)


def ordp(x, p):
    x = F(x)
    need(x, "valuation of zero")
    def cnt(z):
        i = 0
        while z % p == 0:
            z //= p
            i += 1
        return i
    return cnt(x.numerator)-cnt(x.denominator)


def top(h, n):
    M=3*h*(h-1)
    d=3*(h-1)*(h-1)//2-1
    u=[F(1,h)]
    for i in range(1,n+1):
        k=1-2*d+i
        c=k*sum(u[j]*u[i-j] for j in range(1,i))-6*u[-1]+3*(i==2)+6*(i==1)
        u.append(c*F(h,2*(M-i)))
    return u


def dy(i):
    return i > 0 and (i & (i-1)) == 0


def ranks(q, w, parity, active=None):
    d=q+w
    ids=[i for i in range(q,d+1) if (i&1) == parity and (active is None or i in active)]
    slots={i:1<<j for j,i in enumerate(ids)}
    piv={}
    for k in range(d+1,2*q):
        if (k&1) != parity or (parity == 0 and dy(k)):
            continue
        row=0
        s=2
        while s<q:
            row ^= slots.get(k-s,0)
            s *= 2
        while row and row.bit_length() in piv:
            row ^= piv[row.bit_length()]
        if row:
            piv[row.bit_length()]=row
    return len(ids)-len(piv)


def critical(q, w):
    j=1<<(q-1).bit_length()
    if j>q+w:
        return True
    s=2
    while s<q:
        if q+w < j+s < 2*q:
            return True
        s*=2
    return False


def clock3(n):
    # X'=1-3yX, y-coordinate inverse X(y)=sum a_k y^(2k+1).
    a=F(1)
    vals=[]
    for i in range(n):
        if i:
            a *= F(-3,2*i+1)
        vals.append(ordp(a,3))
    return vals


def arith(sz):
    n=sz
    score=[]
    for bb in (F(1,4), F(3,8), F(-5,16), F(15,28), F(1,2), F(-5,6), F(7,2)):
        h=low(bb,n)
        P=[-1]+h[1:]
        need(not any(residual(P,[0,bb],i) for i in range(1,min(n,19))), "bottom independent equation")
        for i in range(2,n+1):
            z=ordp(h[i],2)
            if ordp(bb,2)<=-2:
                need(z==i*(1+ordp(bb,2)), "denominator depth")
            else:
                k=i//4
                need(z>=k+1 and ((z==k+1) == dy(k+1)), "quartile leading clock")
        score.append(tuple(h[:7]))
    for t in range(2,sz+1):
        for sign in (-1,1):
            h=1+2*sign*t
            u=top(h,4)
            M=3*h*(h-1)
            a=ordp(u[2],2)
            need(a==-1-ordp(M-2,2) and ordp(u[3],2)==a, "top first slope")
            need(ordp(u[4],2)==2*a-1-ordp(M-4,2), "top second slope")
            d=6*t*t-1
            for i in range(5):
                c=(1-2*d+i)*sum(u[j]*u[i-j] for j in range(i+1))-6*(u[i]+(u[i-1] if i else 0))+3*([1,2,1,0,0][i])
                need(c==0,"descending top equation")
    P=low(F(0),n)
    for i in range(1,n+1):
        u=P[i]/3
        v=2*i-1
        while v % 3 == 0:
            v//=3
        need(u.denominator%3!=0 and u.numerator*pow(u.denominator,-1,3)%3==int(v==1),"ternary clock")
    vals=clock3(n)
    need(vals[:2]==[0,0] and min(vals[2:])>=1,"inverse reversion coefficients")
    return repr(score), tuple(vals)


def polcam(d,p):
 step=(2*p.bit_length()+2*d.bit_length()+9)//8
 def pack(poly):
  return int.from_bytes(b''.join(v.to_bytes(step,'little') for v in poly),'little')
 def unpack(z,num):
  b=z.to_bytes(step*num,'little')
  return [int.from_bytes(b[i:i+step],'little') for i in range(0,len(b),step)]
 J=[0,0,1]
 for n in range(3,d-1):
  S=sum(J[i]*J[n-i] for i in range(2,(n+1)//2))*2
  if n%2==0:S+=J[n//2]*J[n//2]
  C=unpack(S,n-3) if n>=4 else []
  L=unpack(J[-1],n-2)
  y=[0]*(n-1)
  for i,x in enumerate(L):y[i]+=6*(n-1)*x;y[i+1]-=6*(n-2)*x
  for i,x in enumerate(C):y[i]+=3*(n-1)*x;y[i+2]-=4*(n-1)*x
  inv=pow(2*n-1,-1,p)
  J.append(pack([(x*inv)%p for x in y]))
 return J,unpack
def trim(x):
 while x and not x[-1]:x.pop()
 return x
def mpgcd(a,b,p):
 while b:
  iv=pow(b[-1],-1,p)
  while len(a)>=len(b):
   l=len(a)-len(b);c=a[-1]*iv%p
   for k,x in enumerate(b):a[l+k]=(a[l+k]-c*x)%p
   trim(a)
  a,b=b,a
 return a
def dense(t,p):
 d=6*t*t-1;J,unpack=polcam(d,p);out=[]
 for h in (1-2*t,1+2*t):
  u=[pow(h,-1,p)]
  for i in range(1,6):
   c=(1-2*d+i)*sum(u[j]*u[i-j] for j in range(1,i))-6*u[-1]+3*(i==2)+6*(i==1)
   u.append(c*h*pow(2*(3*h*(h-1)-i),-1,p)%p)
  eq=[]
  for i in (2,3):
   n=d-i
   one=unpack(J[n]*J[n-2],2*n-5)
   two=unpack(J[n-1]*J[n-1],2*n-5)
   eq.append(trim([(u[i+1]*u[i+1]*x-u[i]*u[i+2]*y)%p for x,y in zip(one,two)]))
  deg=[len(x)-1 for x in eq]
  need(deg==[2*d-10,2*d-12], 'leading resultant degree collapse')
  gg=mpgcd(eq[0][:],eq[1][:],p)
  need(len(gg)==1, 'specialized gcd not constant')
  for beta in (0,1,2):
   H=[0,3*(1-beta)%p]
   for n in range(2,d-1):
    con=sum(H[j]*H[n-j] for j in range(1,n))
    H.append(((n-1)*con+6*beta*H[n-1]-3*(n==2)*beta*beta)*pow(2*n-1,-1,p)%p)
   for i in (2,3):
    val=0
    for c in reversed(eq[i-2]):val=(val*beta+c)%p
    lhs=val*H[2]*H[2]%p
    rhs=(u[i+1]**2*H[d-i]*H[d-i-2]-u[i]*u[i+2]*H[d-i-1]**2)%p
    need(lhs==rhs,'independent top/low polynomial evaluation')
  out.append((h,deg,len(gg)-1))
 return out


def odd_scaled(n):
    shape=[]
    for p in (5,7,11,13,17,19,23):
        D=F(1)
        a=(p-1)//2
        vs=[]
        for j in range(n):
            if j:
                D *= F(-3,2*j+1)
            v=(p-1)*ordp(D,p)+2*j
            need(v>=0 and (v==0)==(j in (0,a)), "scaled inverse valuation")
            vs.append(v)
        G=low(F(0),n)
        gamma=F((-3)**a)
        for j in range(1,p-1,2):
            gamma /= j
        g=gamma.numerator*pow(gamma.denominator,-1,p)%p
        for i in range(1,n+1):
            H=G[i]/3
            v=(p-1)*ordp(H,p)+2*i-2
            u=2*i-1
            e=0
            while u % p == 0:
                e+=1
                u//=p
            need(v>=0 and (v==0)==(u==1),"scaled direct clock")
            if v==0:
                h=H*p**((2*i-2)//(p-1))
                need(h.numerator*pow(h.denominator,-1,p)%p==pow(-g,e,p),"scaled clock coefficient")
        shape.append(tuple(vs))
    return tuple(shape)


def independent_rows():
    d,q=5,2
    z=Proof(d,q)
    scale=None
    for seed in (1,2,4):
        T=[0]*q+[seed**j+j+1 for j in range(1,d-q+2)]
        H=[F(-1)]
        for i in range(1,d+1):
            H.append(-F(residual(H+[0],T,i),2*i-1))
        vs=[]
        for k,poly in enumerate(z.rows,d+1):
            ev=sum(c*product_monom(m,T[q:]) for m,c in poly.items())
            orig=residual(H,T,k)
            need(orig and ev,"row probe zeros")
            vs.append(F(ev,orig))
        if scale is not None:
            need(scale==vs,"primitive affine row not proportional to original residual")
        scale=vs
    return tuple(scale)


def product_monom(m,params):
    a=1
    for j,x in enumerate(params):
        a*=x**((m>>(6*j)) & 63)
    return a


def probe():
    a=arith(16),independent_rows()
    m=load_chains()
    b=replay(m[0][0],m[0][1],m[0][2])
    v=[]
    for q in range(4,26):
        for w in range(1,q):
            v.append((ranks(q,w,0),ranks(q,w,1),critical(q,w)))
    return repr((a,b,v,Proof(5,2).rows,dense(2,65521),odd_scaled(16)))


def negatives():
    raw=Path(__file__).read_text(encoding="utf-8")
    src=raw.split("def negatives():")[0]
    changes=(
        ("R=add(R,T[k],-3)","R=add(R,T[k],-4)"),
        ("F(1,2*k-1)","F(1,2*k+1)"),
        ("mul(H[i],H[k-i]),k-1","mul(H[i],H[k-i]),k+1"),
        ("mul(T[i],H[k-i]),6","mul(T[i],H[k-i]),5"),
        ("mul(T[i],T[k-i]),-3","mul(T[i],T[k-i]),-4"),
        ("mul(H[i],H[k-i]),1-k","mul(H[i],H[k-i]),2-k"),
        ("mul(T[i],H[k-i]),-6","mul(T[i],H[k-i]),-4"),
        ("mul(T[i],T[k-i]),3","mul(T[i],T[k-i]),2"),
        ("-u//gcd0, ab-b","u//gcd0, ab-b"),
        ("-u//gg, lead-t","u//gg, lead-t"),
        ("3*(1-b), 3-4*b*b","3*(1+b), 3-4*b*b"),
        ("3-4*b*b]","3-3*b*b]"),
        ("6*(i-1) - 6*b*(i-2)","6*(i-1) - 6*b*(i-1)"),
        ("(i-1)*c)/(2*i-1)","(i-1)*c)/(2*i+1)"),
        ("(1-k)*prod(P,P)","(2-k)*prod(P,P)"),
        ("M=3*h*(h-1)","M=3*h*(h+1)"),
        ("k=1-2*d+i","k=1-2*d-i"),
        ("-6*u[-1]+3*(i==2)","-5*u[-1]+3*(i==2)"),
        ("F(h,2*(M-i))","F(h,2*(M+i))"),
        ("(parity == 0 and dy(k))","(parity == 1 and dy(k))"),
        ("row ^= slots.get(k-s,0)","row ^= slots.get(k-s+1,0)"),
        ("s *= 2","s *= 3"),
        ("q+w < j+s < 2*q","q+w < j+s < q"),
        ("a *= F(-3,2*i+1)","a *= F(-3,2*i+3)"),
        ("J[n]*J[n-2]","J[n]*J[n-3]"),
        ("y[i+2]-=4*(n-1)*x","y[i+2]-=3*(n-1)*x"),
        ("u[i+1]*u[i+1]*x","u[i+1]*u[i]*x"),
        ("(p-1)*ordp(D,p)+2*j","(p-1)*ordp(D,p)+j"),
        ("h.numerator*pow(h.denominator,-1,p)%p","h.numerator*pow(h.denominator,-1,p)%p+1"),
    )
    old=probe()
    fast=load_chains()
    for a,b in changes:
        need(a in src,"missing change")
        scope={"__name__":"test_mutant"}
        exec(compile(src.replace(a,b),"<mutated>","exec"),scope)
        try:
            new=scope["probe"]()
        except (ArithmeticError,ValueError,IndexError,KeyError,OverflowError):
            continue
        need(old != new,"surviving source mutation "+a)
    return len(changes)


def do_rank():
    total=0
    events=[]
    for w in range(1,181):
        for q in range(5*w//2+1,3*w+4):
            if w<=3:
                continue
            v=(ranks(q,w,0),ranks(q,w,1),critical(q,w))
            need(v==(0,0,True),"dyadic-window full rank")
            total+=1
    for n in range(3,11):
        w=1<<n
        q=5*w//2
        need(ranks(q,w,0)>0,"resonant idealized pole direction")
        j=3*w
        shifts=[j+(1<<k) for k in range(1,q.bit_length()) if q+w<j+(1<<k)<2*q]
        need(shifts==[4*w],"resonance location")
    for n in range(5,11):
        m=1<<n
        for e in range(3,n-1):
            c=1<<e
            q,d=m+c,2*m
            for u,v in ((c-1,c//2-1),(c//2,c//4)):
                a=set(range(q,q+u+1))|set(range(d-v,d+1))
                need(ranks(q,d-q,0,a)==ranks(q,d-q,1,a)==0 and critical(q,d-q),"two separated blocks")
                events.append((m,c,u,v))
    return total,events


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    b=Path(__file__).read_bytes()
    need(not b.startswith(b"\xef\xbb\xbf") and b"\r" not in b and max(map(len,b.splitlines()))<=240,"source bytes")
    for t in ast.walk(ast.parse(b.decode("utf-8"),feature_version=9)):
        need(type(t).__name__ not in ("Assert","Match"),"syntax")
        need(not isinstance(t,ast.Attribute) or t.attr!="bit_count","Python API")
        need(not isinstance(t,ast.Constant) or not isinstance(t.value,float),"floating point")
        if isinstance(t,ast.BinOp) and isinstance(t.op,ast.Pow):
            need(not isinstance(t.right,ast.UnaryOp) or not isinstance(t.right.op,ast.USub),"negative exponent")
    al=arith(128)
    odd_scaled(140)
    need(all(65521 % j for j in range(2,256)),"prime 65521")
    qq=[dense(t,65521) for t in range(2,10)]
    chains=load_chains()
    r=[(q,w)+replay(q,w,path) for q,w,path in chains]
    nr=negatives()
    n,e=do_rank()
    print("jc2_2q5w finite affine identities:",len(r),"new rows:",sum(x[2] for x in r),"reductions:",sum(x[3] for x in r))
    print("jc2_2q5w dyadic ranks:",n,"two-band instances:",len(e),"arithmetic precision:",128)
    print("jc2_2q5w top pair: 16 branchwise coprime resultant checks; d=23..485 square family")
    print("jc2_2q5w certificate SHA256:",hashlib.sha256(repr((r,e)).encode("ascii")).hexdigest())
    print("jc2_2q5w genuine source mutations rejected:",nr)
    print("PASS jc2_2q5w (single GGV slice only)")


if __name__=="__main__":
    main()
