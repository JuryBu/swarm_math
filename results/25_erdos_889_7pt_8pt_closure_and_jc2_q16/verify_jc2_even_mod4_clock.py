"""Reproducible coefficient tests; no third-party dependencies."""
import ast
import hashlib
import math
import sys
from fractions import Fraction as F
from pathlib import Path


class Check(Exception):
    pass


def ck(x, tag):
    if not x:
        raise Check(tag)


def vm(x):
    if not x:
        return 100000
    x = F(x)
    a, b = abs(x.numerator), x.denominator
    return (a & -a).bit_length() - (b & -b).bit_length()


def res(x, m):
    x = F(x)
    return x.numerator * pow(x.denominator, -1, m) % m


def form(t, nmax, e=1):
    """Original E with P=-1+H; no linear/Hessian formula."""
    t = [F(t.get(k, 0)) for k in range(nmax + 1)]
    h = [F(0)]
    for n in range(1, nmax + 1):
        rhs = 3 * e * (n == 1) - 3 * t[n]
        for i in range(1, n):
            rhs += (n-1)*h[i]*h[n-i] + 6*t[i]*h[n-i] - 3*t[i]*t[n-i]
        h.append(rhs / (2*n-1))
    return h


def add(x, y, f=1):
    return [a+f*b for a, b in zip(x, y)]


def conv(x, y, n):
    return sum(x[i]*y[n-i] for i in range(n+1))


def sigma(i, j):
    if i == j:
        return F(-6*(i+1), (2*i-1)*(4*i-1))
    return F(-6*(4*i*j+i+j-2), (2*i-1)*(2*j-1)*(2*i+2*j-1))


def linear(c, y):
    v = []
    for n in range(len(c)):
        rhs = (n+2)*conv(c,y,n) + y[n]
        rhs += 2*(n-1)*sum(c[i]*v[n-i] for i in range(1,n+1))
        v.append(rhs / (2*n-1))
    return add(y,v,2)


def hessian(c,y,first):
    v = [(a-b)/2 for a,b in zip(first,y)]
    out = []
    for n in range(len(y)):
        z = (n+2)*conv(y,y,n) + 4*(n+2)*conv(y,v,n) + 4*(n-1)*conv(v,v,n)
        z += 2*(n-1)*sum(c[i]*out[n-i] for i in range(1,n+1))
        out.append(z / (2*n-1))
    return out


def response(q, offset, val):
    """Return 1st/2nd order from original via +/- input, within the no-cubic window."""
    n = 3*q-1
    yp = {q+i:v for i,v in zip(offset,val)}
    base = form({},n)
    plus = form(yp,n)
    minus = form({k:-v for k,v in yp.items()},n)
    a = [(i-j)/2 for i,j in zip(plus,minus)]
    b = [(i+j)/2-k for i,j,k in zip(plus,minus,base)]
    y = [F(yp.get(i,0)) for i in range(n+1)]
    c = list(base)
    c[0] = F(-1)
    ck(linear(c,y)==a,'linear')
    ck(hessian(c,y,a)==b,'hessian')
    for k in range(n+1):
        ck(vm(b[k]-(2+k)*conv(y,y,k))>=2,'hessian congruence')
    return a,b


def deep_cost(q, i):
    if i==0:
        return 0
    if i==1:
        return 1
    if i in (2,3):
        return 2 + vm(q) + i-2
    return 5 + 2*vm(q)


def deep_rows(q):
    """Tropical balance for the first four genuine quadratic overrun rows."""
    d=2*q-1
    r=101
    c=F(1-r,2)
    s=[c,-1+c]
    for h in (2,3,4):
        k=2*q+h
        known=[vm(sigma(q+i,q+h-i))+s[i]+s[h-i] for i in range(1,h//2+1)]
        shifted=[2+s[i]+s[j] for i in range(h) for j in range(i,h) if i+j<h]
        yval=min(known)-vm(sigma(q,q+h))-s[0]
        ck(known.count(min(known))==1 and min(known)<min(shifted+[1+(h%2==0)-r]),'dominance')
        ck(yval==c-deep_cost(q,h),'price')
        s.append(yval)
    ck(vm(F(18*(d-1),(2*d-1)*(2*d+1)))==2,'shift valuation')


def shifted3(d):
    a=108*(58*d**3+82*d*d-117*d-128)
    return F(a,5*(2*d-1)*(2*d+1)*(2*d+3)*(2*d+5))


def mixed_shift(q):
    a=-36*(16*q**4+56*q**3+80*q*q+16*q-3)
    return F(a,(2*q-1)*(2*q+1)*(2*q+3)*(4*q+1)*(4*q+3))


def test_resonance():
    for q in (6,10,18):
        d=2*q-1
        a,_=response(q,[d-q],[1])
        _,b=response(q,[0,1],[1,1])
        _,b0=response(q,[0],[1])
        _,b1=response(q,[1],[1])
        k=d+3
        ck(a[k]==shifted3(d) and vm(a[k])==2,'shift3')
        ck(b[k]-b0[k]-b1[k]==mixed_shift(q) and vm(mixed_shift(q))==2,'mixed shift1')
        if q%8==2:
            ck(vm(sigma(q+1,q+1))==3 and vm(sigma(q,q+2))==3,'next diagonal')


def face(q,r,yval):
    d=2*q
    kappa=1+vm(q+1)+2*yval
    if kappa < 1-r:
        return (kappa==F(1,2)-r,d)
    if kappa == 1-r:
        return (False,None)
    return (q%2==0,d-1)


def test_front():
    for q in (4,6,8,10):
        d=2*q-1
        a,b=response(q,[q-1],[1])
        ck(a[d+1]==F(18*(d-1),(2*d-1)*(2*d+1)) and vm(a[d+2])==1,'last column')
        for j in range(q,d):
            u,_=response(q,[j-q],[1])
            ck(vm(u[d+1])>=2 and vm(u[d+2])>=1,'other columns')
        for i,j in [(q,q),(q,q+1),(q+1,q+1),(q,q+2)]:
            if i==j:
                _,b=response(q,[i-q],[1])
                z=b[i+j]
            else:
                _,b=response(q,[i-q,j-q],[1,1])
                _,bi=response(q,[i-q],[1])
                _,bj=response(q,[j-q],[1])
                z=b[i+j]-bi[i+j]-bj[i+j]
            ck(z==sigma(i,j),'diagonal or mixed')
    for q in (8,12,16,20,32):
        deep_rows(q)
    for q in range(4,12):
        d=2*q
        for r in (2,4,7):
            for z in range(-40,9):
                v=F(z,4)
                k=vm(sigma(q,q))+2*v
                if k<1-r:
                    ref=(2*k==1-2*r,d)
                elif k==1-r:
                    ref=(False,None)
                else:
                    ref=(max(i for i in range(q,d+1) if i%4==3)+2>=d,d-1)
                ck(face(q,r,v)==ref,'face')


# Exact Q(sqrt(2)); a+b*sqrt(2).
def pair(a,b=0):
    return (F(a),F(b))


def plus(x,y):
    return (x[0]+y[0],x[1]+y[1])


def scale(x,f):
    return (x[0]*f,x[1]*f)


def times(x,y):
    return (x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])


def pc(x,y,k):
    out=pair(0)
    for i in range(max(0,k-len(y)+1),min(k,len(x)-1)+1):
        out=plus(out,times(x[i],y[k-i]))
    return out


def odd_formula(c,p,j,d,k):
    if k%2==0 or k<j:
        return 0
    m=k-j
    a=res(c[m]/2,2) if k<=d else 0
    b=res(p[m][0]/2,2) if m<=d else 0
    return (a+b)%2


def odd_case(j,d,b):
    """Build arbitrary P, exact first-window T through inverse affine relation; test E residual."""
    c=form(b,2*d)
    c[0]=F(-1)
    p=[pair(c[i]) for i in range(d+1)]
    for n in range(j,d+1):
        if n%2:
            p[n]=plus(p[n],pair(2*(n%3-1)))
        else:
            p[n]=plus(p[n],pair(2-n%5,F(1,2) if n==j else 0))
    a=[plus(p[i],pair(-c[i])) for i in range(d+1)]
    cq=[pair(z) for z in c]
    v=[]
    for n in range(d+1):
        top=plus(scale(pc(cq,a,n),n+2),a[n])
        for h in range(1,n+1):
            top=plus(top,scale(v[n-h],-6*(c[h]-b.get(h,0))))
        v.append(scale(top,F(-1,3)))
    t=[plus(plus(p[i],pair(b.get(i,0)-c[i])),scale(v[i],-2)) for i in range(d+1)]
    for k in range(1,2*d+1,2):
        e=plus(scale(pc(p,p,k),1-k),scale(pc(t,p,k),-6))
        e=plus(e,scale(pc(t,t,k),3))
        if k<=d:
            e=plus(e,plus(p[k],scale(t[k],-3)))
        if k==1:
            e=plus(e,pair(-3))
        ck(vm(e[0])>=2 and vm(e[1])>=1,'odd divisibility')
        ck(res(e[1]/2,2)==odd_formula(c,p,j,d,k),'odd residue')


def test_odd():
    for j in (8,16):
        for d in (j+1,3*j//2,2*j-3):
            for b in ({1:1},{1:3,2:2,3:2},{1:5,2:1,4:3}):
                odd_case(j,d,b)
        c=form({1:1},2*j)
        for m in range(1,2*j,2):
            ref=(m>=3 and ((m-1)&(m-2))==0)
            ck(bool(res(c[m]/2,2))==ref,'B=t support')


def hor(x,seq):
    a=0
    for b in seq:
        a=a*x+b
    return a


def top(h):
    d=3*(h-1)**2/2-1
    m=3*h*(h-1)
    u=[1/h]
    for i in range(1,5):
        a=(1-2*d+i)*sum(u[s]*u[i-s] for s in range(1,i))
        a += -6*u[-1]+6*(i==1)+3*(i==2)
        u.append(h*a/(2*(m-i)))
    return u[2]*u[4]/u[3]**2


def delta(z):
    x=z*z
    dig=(243,-891,-486,5373,-7503,4605,-1350,137)
    a=(3*x-3*z-4)*(3*x-3*z-2)*(3*x+3*z-4)*(3*x+3*z-2)
    b=(3*z**3-3*x-3*z+1)*(3*z**3+3*x-3*z-1)
    return -3*z*hor(x,dig)/(a*b*b)


def test_top():
    shift=(243,5913,59778,326133,1037505,1923369,1921746,797825)
    for k in range(2,50):
        z=F(k+8,3)
        ck(top(1+z)-top(1-z)==delta(z),'conjugation')
        ck(hor(z*z,(243,-891,-486,5373,-7503,4605,-1350,137))==hor(z*z-4,shift),'positivity')
    for d in range(6,1001):
        n=6*(d+1)
        v=math.isqrt(n)
        ck((v*v==n)==(d%6==5 and math.isqrt((d+1)//6)**2==(d+1)//6),'descent')


def topthree(h,c):
    d=3*(h-1)**2/2-1
    m=3*h*(h-1)
    u=[1/h]
    ts=(F(1),F(1),c,F(0),F(0),F(0))
    for n in range(1,6):
        rhs=(1-2*d+n)*sum(u[i]*u[n-i] for i in range(1,n))
        rhs-=6*sum(ts[i]*u[n-i] for i in range(1,n+1))
        rhs+=3*conv(ts,ts,n)
        u.append(h*rhs/(2*(m-n)))
    return u


def test_three():
    for s in range(2,15):
        for h in (F(1-2*s),F(1+2*s)):
            for c in (F(1),F(2),F(1,3),F(8,5)):
                u=topthree(h,c)
                d=6*s*s-1
                ts=[F(1),F(1),c,F(0),F(0),F(0)]
                for i in range(6):
                    ck((1-2*d+i)*conv(u,u,i)-6*conv(ts,u,i)+3*conv(ts,ts,i)==0,'original top')
                m=3*h*(h-1)
                v=-1-vm(m-2)
                w=2*v-1-vm(m-4)
                ck(list(map(vm,u[2:6]))==[v,v,w,w] and v>w,'three valuations')


def clock(e,D,N,mod):
    h=[0,0,res(3*e*e-1-D,mod)]
    for n in range(3,N+1):
        acc=(6*e*(n-1)-3*(n-2))*h[n-1]
        if n==3:
            acc+=(18*e-12)*D
        else:
            acc+=6*D*h[n-2]-3*D*D*(n==4)
        summ=2*sum(h[i]*h[n-i] for i in range(2,(n+1)//2))
        if not n%2:
            summ+=h[n//2]**2
        h.append(res((acc+(n-1)*summ)/(2*n-1),mod))
    return h


def is10(n):
    return n>=4 and not ((n>>(n.bit_length()-2))&1)


def bit11(n):
    L=1<<(n.bit_length()-2)
    r=n-3*L
    z=r-r%2
    return int(z<L//2)^int(is10(z))^int(r==1)


def test_clock():
    for e,D in ((F(2),F(1)),(F(4,7),F(7,5)),(F(2,5),F(5,3)),(F(1),F(1)),(F(3,7),F(7,3)),(F(1),F(2))):
        nmax=73
        orig=form({1:F(1,2),2:D},nmax,e=e)
        for mod in (4,8,16):
            h=clock(e,D,nmax,mod)
            ck(all(h[n]==res(orig[n],mod) for n in range(2,nmax+1)),'modular convolution')
        h=clock(e,D,200,4)
        for n in range(12,201):
            if not is10(n) and vm(D)==0:
                if vm(e)>0:
                    ck(h[n]==2*bit11(n),'prefix11')
                else:
                    ck(h[n]%2==1,'odd e prefix11')
        for n in range(4,201):
            if vm(D)==0 and vm(e)==0:
                ck(bool(h[n]%2)==(not is10(n)),'odd e binary tree')
    for n,pat in ((212,[0,0,0]),(482,[0,4,4])):
        ck(clock(F(2),F(1),n+1,8)[n-1:n+2]==pat,'interior mod8')
    for a in range(3,10):
        L=1<<a
        ck(sum(bit11(n) for n in range(3*L,4*L))==L//2+1,'density')


def all_checks():
    test_front()
    test_resonance()
    test_odd()
    test_top()
    test_three()
    test_clock()


MUT=(
 ('4*i*j+i+j-2','4*i*j+i+j+2','test_front'),
 ('-6*(i+1)','-6*(i-1)','test_front'),
 ('(n+2)*conv(c,y,n)','(n+1)*conv(c,y,n)','test_front'),
 ('2*(n-1)*sum(c[i]*v','2*(n+1)*sum(c[i]*v','test_front'),
 ('4*(n+2)*conv(y,v,n)','4*(n+1)*conv(y,v,n)','test_front'),
 ('4*(n-1)*conv(v,v,n)','4*(n+1)*conv(v,v,n)','test_front'),
 ('2 + vm(q) + i-2','1 + vm(q) + i-2','test_front'),
 ('5 + 2*vm(q)','5 + vm(q)','test_front'),
 ('yval=min(known)-vm','yval=min(known)+vm','test_front'),
 ('82*d*d-117*d','82*d*d+117*d','test_resonance'),
 ('80*q*q+16*q','80*q*q-16*q','test_resonance'),
 ('kappa=1+vm(q+1)+2*yval','kappa=1+vm(q+1)+yval','test_front'),
 ('kappa==F(1,2)-r','kappa==F(1,2)+r','test_front'),
 ('return (q%2==0,d-1)','return (q%2==1,d-1)','test_front'),
 ('k%2==0 or k<j','k%2==1 or k<j','test_odd'),
 ('if k<=d else 0','if k<d else 0','test_odd'),
 ('a+b)%2','a*b)%2','test_odd'),
 ('top,scale(v[n-h],-6*','top,scale(v[n-h],3*','test_odd'),
 ('scale(v[i],-2)','scale(v[i],-1)','test_odd'),
 ('(1-2*d+i)*sum','(1-2*d-i)*sum','test_top'),
 ('-6*u[-1]+6','-6*u[-1]-6','test_top'),
 ('(2*(m-i))','(2*(m+i))','test_top'),
 ('(3*x-3*z-4)','(3*x+3*z-4)','test_top'),
 ('-3*z*hor(x,dig)','3*z*hor(x,dig)','test_top'),
 ('rhs-=6*sum(ts[i]*u[n-i]','rhs-=3*sum(ts[i]*u[n-i]','test_three'),
 ('rhs+=3*conv(ts,ts,n)','rhs-=3*conv(ts,ts,n)','test_three'),
 ('h*rhs/(2*(m-n))','h*rhs/(2*(m+n))','test_three'),
 ('6*e*(n-1)-3*(n-2)','6*e*(n-2)-3*(n-2)','test_clock'),
 ('(18*e-12)*D','(18*e-6)*D','test_clock'),
 ('6*D*h[n-2]','6*D*h[n-1]','test_clock'),
 ('summ+=h[n//2]**2','summ+=2*h[n//2]**2','test_clock'),
 ('not ((n>>(n.bit_length()-2))','not ((n>>(n.bit_length()-1))','test_clock'),
 ('z=r-r%2','z=r+r%2','test_clock'),
 ('int(z<L//2)','int(z<=L//2)','test_clock'),
 ('^int(r==1)','^int(r==0)','test_clock'),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw=Path(__file__).read_bytes()
    ck(not raw.startswith(b'\xef\xbb\xbf') and b'\r' not in raw and max(map(len,raw.splitlines()))<=240,'source')
    source=raw.decode('utf-8')
    for a in ast.walk(ast.parse(source)):
        ck(type(a).__name__ not in ('Match','Assert'),'AST statement')
        ck(not isinstance(a,ast.Constant) or not isinstance(a.value,float),'AST float')
        ck(not isinstance(a,ast.Attribute) or a.attr not in ('bit_count','pairwise'),'AST API')
        ck(not (isinstance(a,ast.BinOp) and isinstance(a.op,ast.Pow) and isinstance(a.right,ast.UnaryOp)),'AST negative power')
    all_checks()
    core=source.split('\nMUT=(',1)[0]
    for a,b,which in MUT:
        ck(core.count(a)==1,'mutant location '+a)
        env={'__name__':'changed'}
        exec(compile(core.replace(a,b),'mutant','exec'),env)
        try:
            env[which]()
        except env['Check']:
            continue
        raise Check('mutant survived '+a)
    print('jc2_mod4 OK: formal E / independent affine-Hessian / true overrun rows / d=2q alternatives')
    print('Q(sqrt(2)) odd residual / binary odd support / true-top conjugate descent / mod 4,8,16 clocks')
    print('true-top-three rational-branch fixtures: 104; normalized middle ratio checked')
    print('semantic source mutations killed: %d/%d; all exact coefficients, no external packages' % (len(MUT),len(MUT)))


if __name__=='__main__':
    main()
