import ast
import itertools
import sys
from fractions import Fraction as F
from pathlib import Path


def top_roots(d, p):
    return [g for g in range(1, p) if ((1-2*d)*g*g-6*g+3) % p == 0]


def first_window(q, d, p):
    c, a = [p-1], [[0]*(d-q+1)]
    for k in range(1, d+1):
        inv = pow(2*k-1, p-2, p)
        s = sum(c[i]*c[k-i] for i in range(1, k))
        c.append(((k-1)*s+3*(k == 1))*inv % p)
        av = []
        for j in range(q, d+1):
            z = -3*(j == k) + (6*c[k-j] if j < k else 0)
            z += 2*(k-1)*sum(a[i][j-q]*c[k-i] for i in range(j, k))
            av.append(z*inv % p)
        a.append(av)
    return c, a


def eliminate(q, d, p, g):
    c, a = first_window(q, d, p)
    den = ((2-2*d)*g-3) % p
    if not den:
        raise ValueError("bad second pivot")
    b = 3*(g-1)*pow(den, p-2, p) % p
    n = d-q
    y = [[0]*n for _ in range(d+1)]
    for j in range(q, d-1):
        y[j][j-q+1] = 1
    for k, ratio in [(d-1, b), (d, g)]:
        coeff = (a[k][k-q]-ratio) % p
        if not coeff:
            raise ValueError("bad affine pivot")
        iv = pow(coeff, p-2, p)
        for h in range(n):
            base = c[k]*(h == 0)+sum(a[k][j-q]*y[j][h] for j in range(q, k))
            y[k][h] = -base*iv % p
    u = [[(c[k]*(h == 0)+sum(a[k][j-q]*y[j][h] for j in range(q, k+1))) % p for h in range(n)] for k in range(d+1)]
    return u, y


def quadrics(q, d, p, g):
    u, y = eliminate(q, d, p, g)
    n = d-q
    rows = []
    for k in range(d+1, 2*d-1):
        row = {}
        for h in range(n):
            for j in range(h, n):
                val = 0
                for i in range(k-d, d+1):
                    v = k-i
                    val += (1+(h != j))*((1-k)*u[i][h]*u[v][j]+3*y[i][h]*y[v][j])
                    val -= 6*(y[i][h]*u[v][j]+(y[i][j]*u[v][h] if h != j else 0))
                row[h, j] = val % p
        rows.append(row)
    return rows


def pack_reduce(x, unit, mask, bits, p, mu):
    quotient = ((x*mu) >> (2*bits)) & mask
    u = x-quotient*p
    flag = ((u+((1 << (bits+1))-p)*unit) >> (bits+1)) & unit
    return u-flag*p


def tableau(rows, n, order, p):
    bits = p.bit_length()
    stride = 4*bits+2
    mu = (1 << (2*bits))//p
    basis = list(itertools.combinations_with_replacement(range(n), order))
    size = len(basis)
    unit = ((1 << (size*stride))-1)//((1 << stride)-1)
    mask = unit*((1 << bits)-1)
    pos = {b:i*stride for i, b in enumerate(basis)}
    piv = {}
    for tail in itertools.combinations_with_replacement(range(n), order-2):
        for row in rows:
            x = sum(a << pos[tuple(sorted(pair+tail))] for pair, a in row.items())
            while x:
                s = ((x & -x).bit_length()-1)//stride*stride
                e = (x >> s) & ((1 << bits)-1)
                if s not in piv:
                    piv[s] = pack_reduce(x*pow(e, p-2, p), unit, mask, bits, p, mu)
                    break
                x = pack_reduce(x+(p-e)*piv[s], unit, mask, bits, p, mu)
        if len(piv) == size:
            break
    return len(piv), size


def ord2(a):
    if not a:
        raise ValueError("zero has no finite price")
    n, k = abs(a.numerator), a.denominator
    return (n & -n).bit_length()-(k & -k).bit_length()


def tilted(q, d):
    tau = max(ord2(i+1) for i in range(q, d+1))
    slope = max(F(0), F(tau-1, 4), F(tau-3, 2))
    return tau, slope, d*slope+F(1+tau, 2)


def hi(i, j):
    if i == j:
        return F(-6*(i+1), (2*i-1)*(4*i-1))
    return F(-6*(4*i*j+i+j-2), (2*i-1)*(2*j-1)*(2*i+2*j-1))


def prices(q, mode):
    e = ord2(q)
    if mode == 'odd':
        a = [F(0), F(-1), F(-2-e), F(-3-e), F(-5-2*e)]
        steps = (5, 6)
    else:
        a = [F(0), F(1, 2), F(1, 2)-e]
        steps = (3, 4)
    for k in steps:
        choices = sorted((ord2(hi(q+i, q+k-i))+a[i]+a[k-i], i) for i in range(1, k//2+1))
        shift = min(2+a[i]+a[j] for i in range(k) for j in range(i, k-i))
        linear = ((1 if k % 2 else 2)-(1 if mode == 'odd' else F(-1, 2)))
        if choices[0][0] >= min([shift, linear]+[x for x, i in choices[1:]]):
            raise ValueError("no strict separation")
        a.append(choices[0][0]-ord2(hi(q, q+k)))
    return a


def formal(y, e, n):
    a = [F(-1)]
    for k in range(1, n+1):
        conv = sum(a[i]*a[k-i] for i in range(1, k))
        yy = sum(y.get(i, 0)*y.get(k-i, 0) for i in range(1, k))
        ya = sum(val*a[k-i] for i, val in y.items() if i < k)
        rhs = (k-1)*conv-3*yy+6*ya-3*y.get(k, 0)+3*e*(k == 1)
        a.append(F(rhs, 2*k-1))
    return a


def reverse(d, h, c, last):
    m = 3*h*(h-1)
    a = [1, 1, c]+[0]*last
    u = [1/h]
    for i in range(1, last+1):
        pairs = sum(u[j]*u[i-j] for j in range(1, i))
        mix = sum(a[j]*u[i-j] for j in range(1, i+1))
        top = sum(a[j]*a[i-j] for j in range(i+1))
        u.append(h*((1-2*d+i)*pairs-6*mix+3*top)/(2*(m-i)))
    return u


def center(d, h):
    m = 3*h*(h-1)
    u = 3*(h-1)/(m-1)
    return h*((3-2*d)*u*u-6*u+3)/(4*d)


def tree(n, e, delta, sq):
    if n == 2:
        return 1 ^ sq(e)
    if n == 3:
        return (1 ^ sq(e)) ^ delta.get(2, 0)
    w = sq(tree(n//2, e, delta, sq))
    return w ^ (delta.get(n-1, 0) if n % 2 else 0)


def patch(q, p, order):
    d = 2*q-1
    roots = top_roots(d, p)
    return [(g,)+tableau(quadrics(q, d, p, g), d-q, order, p) for g in roots]

def border(q,p,g,limit):
    n=q-1
    row=quadrics(q,2*q-1,p,g)
    prev=None
    piv_counts=[]
    for k in range(2,limit+1):
        seq=sorted(itertools.combinations_with_replacement(range(n),k),key=lambda w:w[::-1])
        look={v:t for t,v in enumerate(seq)}
        def parents(w):
            return [(i,w[:j]+w[j+1:]) for j,i in enumerate(w) if not j or i!=w[j-1]]
        free=seq if k==2 else [w for w in seq if all(v in oldfree for i,v in parents(w))]
        slots={v:j for j,v in enumerate(free)}
        f=len(free)
        if not f:return piv_counts+[(len(seq),0,0)]
        bits=p.bit_length()
        # Raw sums have < (number of terms)*p^2 per lane.
        bound=(f+1+(len(prevstd) if prev is not None else 1))*p*p
        width=bound.bit_length()
        stride=(2*width+8+7)//8*8
        unit=((1<<(f*stride))-1)//((1<<stride)-1)
        mu=(1<<width)//p
        divmask=unit*((1<<width)-1)
        # Each lane's reciprocal quotient is at most one below floor.
        def red(x):
            dv=(x*mu>>width)&divmask
            rem=x-dv*p
            hi=((rem+unit*((1<<(bits+1))-p))>>(bits+1))&unit
            return rem-p*hi
        if p>=128:raise ValueError('byte field')
        piv={}
        multiples={}
        onebyte=int.from_bytes(bytes([1])*f,'little')
        tab=[bytes((c*z)%p for z in range(256)) for c in range(p)]
        def insert(x):
            raw=x.to_bytes(f*(stride//8),'little')[::stride//8]
            v=int.from_bytes(raw,'little')
            j=0
            offset_mask=onebyte*(128-p)
            while v:
                skip=((v&-v).bit_length()-1)//8
                v >>= 8*skip
                j+=skip
                e=v&255
                if j not in piv:
                    buf=v.to_bytes(f-j,'little')
                    piv[j]=buf.translate(tab[pow(e,p-2,p)])
                    return
                code=(j,p-e)
                add=multiples.get(code)
                if add is None:
                    add=int.from_bytes(piv[j].translate(tab[p-e]),'little')
                    if j<256:multiples[code]=add
                v+=add
                v-=p*(((v+offset_mask)>>7)&onebyte)
                v >>= 8
                j+=1
        if k==2:
            for r in row:
                insert(sum(co<<(stride*slots[v]) for v,co in r.items()))
            enc={v:1<<(stride*j) for v,j in slots.items()}
        else:
            enc={}
            prod=[[look[tuple(sorted((i,)+v))] for v in prevstd] for i in range(n)]
            val=[0]*len(seq)
            for t in range(len(seq)-1,-1,-1):
                w=seq[t]
                if w in slots:
                    val[t]=1<<(slots[w]*stride)
                    continue
                found=None
                for i,v in parents(w):
                    if v in oldfree:continue
                    z=red(sum(c*val[prod[i][j]] for j,c in prev[v]))
                    if found is None:found=z
                    elif z!=found:insert(red(z+(p-1)*found))
                val[t]=found
                # Process all remaining rows unless the present block already spans.
                if len(piv)==f:break
            enc=dict(zip(seq,val))
        sv=[w for j,w in enumerate(free) if j not in piv]
        piv_counts.append((len(seq),f,len(sv)))
        if not sv or k==limit:break
        # Compress each prestandard generator to standard coordinates via triangular back-substitution.
        stdpos={v:j for j,v in enumerate(sv)}
        canon=[0]*f
        for j in range(f-1,-1,-1):
            if j not in piv:canon[j]=1<<(stride*stdpos[free[j]])
            else:
                b=piv[j]
                canon[j]=red(sum((p-b[i-j])*canon[i] for i in range(j+1,f) if b[i-j]))
        prev={}
        for w,packed in enc.items():
            b=packed.to_bytes(f*(stride//8),'little')
            z=red(sum(canon[j]*c for j,c in enumerate(b[::stride//8]) if c))
            a=z.to_bytes(len(sv)*(stride//8),'little')
            prev[w]=tuple((j,c) for j,c in enumerate(a[::stride//8]) if c)
        oldfree=set(sv)
        prevstd=sv
    return piv_counts

from math import factorial, comb


def jet_data(q, deep):
    e = ord2(q)
    return (F(1, 2)-e, F(1, 2)) if deep else (-2-e, -1)


def scale(h, v_x, v_y):
    j = h//2
    return j*v_x-ord2(factorial(j)) + (h % 2)*v_y


def budget(q, deep, h):
    v_x, v_y = jet_data(q, deep)
    fs = [scale(i,v_x,v_y) for i in range(h+1)]
    goal = fs[h]+ord2(hi(q,q+h))
    direct = [(ord2(hi(q+i,q+h-i))+fs[i]+fs[h-i],i) for i in range(1,h//2+1)]
    if any(a<goal for a,i in direct):
        return False
    if sum(a==goal for a,i in direct)%2!=1:
        return False
    shifted = min(2+fs[i]+fs[j] for i in range(h) for j in range(i,h-i))
    linear = (1 if h%2 else 2) + (F(1,2) if deep else -1)
    return min(shifted,linear)>goal


def bound(q):
    k = min((q-1)//2, 1<<ord2(q))
    f = scale(2*k,*jet_data(q,False))
    return k, 5-2*f, tilted(q,2*q-1)[2]


def cover(q):
    if q<8 or q%4:
        return False
    k,low,cap = bound(q)
    return low>=cap


def top2(d,g):
    den=(2-2*d)*g-3
    return 3*(g-1)/den


def low_block(b,y,n):
    c=formal(b,1,n)
    t=b.copy()
    for j,v in y.items():
        t[j]=t.get(j,0)+v
    p=formal(t,1,n)
    x=[a-h for a,h in zip(p,c)]
    u=[t.get(i,0)-p[i] for i in range(n+1)]
    w=[b.get(i,0)-c[i] for i in range(n+1)]
    gc=[(i+1)*v+(i==0) for i,v in enumerate(c)]
    dx=[(i+1)*a for i,a in enumerate(x)]
    z=[a-k for a,k in zip(u,w)]
    def prod(a,h,k):
        return sum(a[j]*h[k-j] for j in range(k+1))
    res=[]
    for k in range(n+1):
        lin=6*prod(w,z,k)-3*z[k]-2*prod(c,dx,k)-2*prod(gc,x,k)
        defect=2*prod(x,dx,k)-3*prod(z,z,k)
        res.append((lin,defect))
    return res, x


def local_cap(q,d,critical):
    v=[ord2(i+1) for i in range(q,d+1)]
    tau=max(v)
    a = [F(0)]
    for i in range(q,d):
        j=ord2(i+1)
        a.append(F(j-3,2))
        if i+2<=d:a.append(F(j-1,4))
    if critical:a.append(F(tau-1,2))
    s=max(a)
    return tau,s,d*s+F(1+tau,2)


def patches(q,p,N):
    d=2*q-1
    roots=top_roots(d,p)
    if p<=2*d or any(p%a==0 for a in range(2,p) if a*a<=p):
        raise ValueError("not a good prime")
    if len(roots)!=2:
        raise ValueError("not split")
    return [(g,border(q,p,g,N)) for g in roots]


def blind_tail(prices,l,steps):
    a=min([F(1)]+list(prices))
    if a<=0:
        raise ValueError("not an extinct seed")
    L=max(3,l)
    history=[]
    for i in range(steps):
        history.append((L,a))
        L=2*L+1
        a=min(a+1,2*a)
    return history


def blind_mod(e,D,n,s):
    ring=1<<s
    h=[0,0,(3*e*e-1-D.get(2,0))%ring]
    for j in range(3,n+1):
        z=(6*e*(j-1)-3*(j-2))*h[j-1]
        z+=(18*e-12)*D.get(j-1,0)-3*D.get(j,0)
        z+=sum(6*D.get(i,0)*h[j-i]-3*D.get(i,0)*D.get(j-i,0) for i in range(2,j-1))
        z+=(j-1)*sum(h[i]*h[j-i] for i in range(2,j-1))
        h.append(z*pow(2*j-1,(ring//2)-1,ring)%ring)
    return h


# END PRODUCTION
class Refute(Exception):
    pass


def need(ok, msg):
    if not ok:
        raise Refute(msg)


def check_rank(m):
    roots = m['top_roots'](11, 31)
    need(roots == [2, 11], 'top roots')
    for p in (31, 43):
        b = p.bit_length()
        st = 4*b+2
        v = [0, p-1, p, p+1, 2*p, p*p-p, (p*p)//2]
        unit = sum(1 << (j*st) for j in range(len(v)))
        mask = unit*((1 << b)-1)
        x = sum(k << (j*st) for j, k in enumerate(v))
        red = m['pack_reduce'](x, unit, mask, b, p, (1 << (2*b))//p)
        need(red == sum(k%p << (j*st) for j, k in enumerate(v)), 'packed field')
    q, d, p, n = 6, 11, 31, 5
    for g in roots:
        a, t = m['eliminate'](q, d, p, g)
        rows = m['quadrics'](q, d, p, g)
        for scale in (1, 2, 4):
            x = [1]+[scale**i % p for i in range(1, n)]
            y, u = [[sum(k*v for k, v in zip(row, x))%p for row in block] for block in (t, a)]
            for k in range(1, 2*d+1):
                r = sum((1-k)*u[i]*u[k-i]-6*y[i]*u[k-i]+3*y[i]*y[k-i] for i in range(max(0,k-d), min(k,d)+1))
                r += (u[k]-3*y[k] if k <= d else 0)-3*(k == 1)
                want = 0 if k <= d or k >= 2*d-1 else sum(h*x[i]*x[j] for (i,j),h in rows[k-d-1].items())
                need((r-want)%p == 0, 'original field row')
    eq = [{(0,0):1},{(0,1):1}]
    need(m['tableau'](eq, 2, 3, 31) == (3, 4), 'missing power')
    need(m['patch'](6, 31, 3) == [(2,35,35),(11,35,35)], 'joint rank')


def check_tilt(m):
    for q,d in ((8,15),(16,31),(32,63),(2,2),(4,5),(18,35)):
        tau, slope, cap = m['tilted'](q, d)
        v = max(bin(i+1)[::-1].index('1') for i in range(q,d+1))
        need(v == tau, 'maximum order')
        need(slope >= 0 and 1+2*min(1+slope, 2*slope) >= tau, 'slope upper')
        t = slope-F(1, 1000)
        need(t < 0 or 1+2*min(1+t,2*t) < tau, 'slope sharp')
        need(cap == slope*d+F(1+v,2), 'cap')
    need(m['ord2'](F(-12, 5)) == 2 and m['ord2'](F(3, 16)) == -4, 'fraction valuations')


def check_prices(m):
    form = m['formal']
    for q in (6,8,10):
        d = 2*q
        n = d+2
        def resp(j, k, a, b):
            y = {j:a}
            y[k] = y.get(k, 0)+b
            return form(y, 1, n)
        base = form({}, 1, n)
        for i,j in ((q,q),(q,q+1),(q,q+2),(q+1,q+1)):
            x,z,w = resp(i,j,1,1), resp(i,j,1,0), resp(i,j,0,1)
            got = x[i+j]-z[i+j]-w[i+j]+base[i+j]
            need(got/(1+(i==j)) == m['hi'](i,j), 'first quadratic')
        x,y = form({q:1},1,n),form({q:-1},1,n)
        a,b = form({d:1},1,n),form({d:-1},1,n)
        cross = resp(q,q+1,1,1)[n]-x[n]-form({q+1:1},1,n)[n]+base[n]
        need(m['ord2']((a[n]-b[n])/2)>=3 and m['ord2']((x[n]+y[n])/2-base[n])>=3, 'two lifts')
        need(m['ord2'](cross)==2, 'shifted mixed')
    for q in (6,8,12,14,16,24,32):
        e = (q & -q).bit_length()-1
        need(m['prices'](q,'even') == [0,F(1,2),F(1,2)-e,1-e,-2*e], 'even ladder')
        if not q%4:
            z=2+e
            need(m['prices'](q,'odd') == [0,-1,-z,-z-1,-2*z-1,-2*z-2,-3*z-1], 'odd ladder')


def check_joint(m):
    form = m['formal']
    for d in (11,12):
        q=6
        def win(x,a):
            return form({q:F(1),q+1:x,d:a},1,d+2)
        off = d+1
        c,v,z = win(0,0), win(1,0), win(0,1)
        x0, x1 = -c[off]/(v[off]-c[off]), -(z[off]-c[off])/(v[off]-c[off])
        if d == 11:
            row = d+2
            f = win(x0,0)[row]
            a = -f/(win(x0+x1,1)[row]-f)
            u = win(x0+x1*a,a)
            need(u[off] == u[row] == 0,'two overflow rows')
        else:
            h = win(x0,0)[d]
            k = win(x0+x1,1)[d]-h
            norm = k*k-6*k/F(1-2*d)+F(3,1-2*d)
            a0,a1 = h*(F(6,1-2*d)-k)/norm, -h/norm
            p0,p1 = h+k*a0, k*a1
            need(p0 == -F(3,1-2*d)*a1 and p1 == a0+F(6,1-2*d)*a1, 'true top')
            need(win(x0,0)[off] == win(x0+x1,1)[off] == 0 and a1 != 0,'quadratic joint')
    need(form({},1,4)[:3] == [-1,3,3],'base')


def check_reverse(m):
    for s in (2,4,5):
        d=6*s*s-1
        for h in map(F,(1+2*s,1-2*s)):
            mm=3*h*(h-1)
            center0=m['center'](d,h)
            for n in (0,1,5,11):
                c=center0+F(n,2)/(-2*d/(mm-2))
                u=m['reverse'](d,h,c,7)
                a=[1,1,c,0,0,0,0,0]
                need(u[2]-c == F(n,2),'center distance')
                for i in range(8):
                    r=sum((1-2*d+i)*u[j]*u[i-j]-6*a[j]*u[i-j]+3*a[j]*a[i-j] for j in range(i+1))
                    need(r == 0,'raw top coefficients')
                if d == 95 and n == 5:
                    need(list(map(m['ord2'],u[2:])) == [-2,-1,-2,-3,-3,-5],'exact resonance')


def check_tree(m):
    for e in (0,2,3):
        for delta in ({2:1},{2:2,3:1},{2:3,4:2,8:1}):
            sq=lambda a:(0,1,3,2)[a]
            z=[0,0,1^sq(e)^delta.get(2,0)]
            for n in range(3,121):
                z.append(delta.get(n,0)^(z[n-1] if n%2 else sq(z[n//2])^sq(delta.get(n//2,0))))
            for n in range(2,121):
                need(z[n] == (m['tree'](n,e,delta,sq)^delta.get(n,0)),'field recursion')
    for e,B in ((2,{2:1,4:3}),(1,{2:2,3:1}),(4,{2:3,5:1,6:1})):
        y={1:F(1,2)}
        y.update(B)
        a=m['formal'](y,e,25)
        dd={i:v%2 for i,v in B.items()}
        for n in range(2,26):
            need(a[n].denominator%2 and a[n].numerator%2 == (m['tree'](n,e%2,dd,lambda x:x)^dd.get(n,0)),'scaled original')

def check_layer(m):
    for q in (8,12,16,20,24,28,32,40,48,64):
        e=(q&-q).bit_length()-1
        for deep in (False,True):
            xx,yy = m['jet_data'](q,deep)
            need((xx,yy)==((F(1,2)-e,F(1,2)) if deep else (-e-2,-1)),'seed')
            for h in range(3,min(q,2*(1<<e)+2)):
                k=h//2
                v=sum(k//(1<<i) for i in range(1,k.bit_length()+1))
                need(m['scale'](h,xx,yy)==k*xx-v+(h%2)*yy,'factorial slope')
                need(m['budget'](q,deep,h),'exact lowest initial form')
                if h%2==0:
                    u=sum(comb(k,i) for i in range((k+1)//2))
                    if not k%2:u+=comb(k,k//2)//2
                    need(u==1<<(k-1),'half binomial sum')
    need([m['cover'](q) for q in [6,8,20,24,28,32,48,52]]==[False,True,True,True,False,True,True,False],'collision coverage')
    for q,k,L in ((16,7,97),(20,4,43),(24,8,99),(32,15,237)):
        need(m['bound'](q)[:2]==(k,L),'strict endpoint bound')
    for h in (3,5,9,17):
        d=6*h*h-1
        for g in (F(1,1+2*h),F(1,1-2*h)):
            b=m['top2'](d,g)
            need(((1-2*d)*g*g-6*g+3)==0 and ((2-2*d)*g-3)*b==3*(g-1),'both true top rows')


def check_low(m):
    for q in (4,6,7,8):
        for b in ({1:F(2),2:F(5,3)},{2:3,3:-2},{}):
            rows,x=m['low_block'](b,{q:7,q+1:F(2,3),2*q:3},2*q+2)
            need(all(l==r for l,r in rows) and all(l==0 for l,r in rows[:2*q]),'low identity joint originals')
            want=F(2*(q+1)*(1-2*q),3)*x[q]*x[q]
            need(rows[2*q]==(want,want) and want!=0,'first quadratic defect')
    for q,d in [(5,8),(16,31),(32,63),(8,16),(18,36),(10,10),(8,15)]:
        for cr in (True,False):
            J,s,cap=m['local_cap'](q,d,cr)
            need(J==max(ord2(i+1) for i in range(q,d+1)), 'cap J')
            def ok(t):
                if t<0 or (cr and 1+2*t<J):return False
                for i in range(q,d):
                    b=1+t if i+1==d else min(1+t,2*t)
                    if 1+2*b<ord2(i+1):return False
                return True
            need(ok(s) and not ok(s-F(1,100)) and cap==d*s+F(1+J,2),'local sharp budget')


def check_border(m):
    need(m['patches'](6,31,3)==[(g,[(15,15,6),(35,7,0)]) for g in (2,11)],'two original branches')
    for q,p in ((6,31),(8,43)):
        for g in top_roots(2*q-1,p):
            res=m['border'](q,p,g,3)
            z=quadrics(q,2*q-1,p,g)
            for d,(_,_,left) in enumerate(res,2):
                rank,size=tableau(z,q-1,d,p)
                need(left==size-rank,'uncompressed independent Macaulay')
    env=m['border'].__globals__
    saved=env['quadrics']
    try:
        for a,b in ((3,7),(5,9)):
            rows=[{(0,0):1,(0,2):a,(1,2):b},{(0,1):1,(1,2):a,(2,2):b},{(0,1):b,(0,0):a}]
            env['quadrics']=lambda q,d,p,g: rows
            res=m['border'](4,31,1,5)
            for d,(_,_,left) in enumerate(res,2):
                rank,size=tableau(rows,3,d,31)
                need(left==size-rank,'dependent lifted rows')
        rows=[{(0,0):2,(0,2):6},{(0,1):5,(1,2):15},{(0,2):7,(2,2):21}]
        env['quadrics']=lambda q,d,p,g: rows
        res=m['border'](4,31,1,5)
        need([r[-1] for r in res]==[3,4,5,6],'common factor exact quotient')
    finally:
        env['quadrics']=saved
    for p in (19,28):
        try:
            m['patches'](6,p,3)
        except ValueError:
            continue
        raise Refute('reject wrong prime/splitting')


def check_extinction(m):
    need(m['blind_tail']([F(3,8),F(7,8)],5,5)==[(5,F(3,8)),(11,F(3,4)),(23,F(3,2)),(47,F(5,2)),(95,F(7,2))],'ramified budgets')
    for e,D in ((1,{2:2,3:1,4:6}),(3,{3:5,6:2,7:3}),(5,{2:10,3:7,5:9}),(1,{})):
        l=max([1]+list(D))
        y={1:F(1,2)}
        y.update(D)
        ordinary=formal(y,e,29)
        for level in range(1,6):
            ring=1<<level
            L,a=m['blind_tail']([F(1)],l,level)[-1]
            vals=m['blind_mod'](e,D,max(30,L+32),level)
            for i in range(2,30):
                z=ordinary[i]
                need((vals[i]*z.denominator-z.numerator)%ring==0,'original extinction recurrence')
            need(a==level and not any(vals[L+1:]),'all high residues extinguish')

MUT = [
    (6,"F(1, 2)-e, F(1, 2)) if deep","F(3, 2)-e, F(1, 2)) if deep"),
    (6,"(-2-e, -1)","(-3-e, -1)"),
    (6,"j*v_x-ord2(factorial(j))","j*v_x+ord2(factorial(j))"),
    (6,"+ (h % 2)*v_y","+ (h % 2)*v_x"),
    (6,"goal = fs[h]+ord2","goal = fs[h]-ord2"),
    (6,"sum(a==goal for a,i in direct)%2!=1","sum(a==goal for a,i in direct)%2!=0"),
    (6,"for i in range(1,h//2+1)]","for i in range(1,h//2)]"),
    (6,"k = min((q-1)//2, 1<<ord2(q))","k = min((q-2)//2, 1<<(ord2(q)-1))"),
    (6,"return k, 5-2*f","return k, 4-2*f"),
    (6,"return low>=cap","return low<=cap"),
    (6,"den=(2-2*d)*g-3","den=(2-2*d)*g-1"),
    (6,"return 3*(g-1)/den","return 3*(g+1)/den"),
    (7,"c=formal(b,1,n)","c=formal({},1,n)"),
    (7,"gc=[(i+1)*v","gc=[(i+2)*v"),
    (7,"lin=6*prod(w,z,k)-3*z[k]","lin=4*prod(w,z,k)-3*z[k]"),
    (7,"2*prod(x,dx,k)-3*prod(z,z,k)","2*prod(x,dx,k)+3*prod(z,z,k)"),
    (7,"F(j-3,2)","F(j-3,3)"),
    (7,"if i+2<=d:a.append(F(j-1,4))","if i+2<=d:a.append(F(j-1,3))"),
    (7,"if critical:a.append(F(tau-1,2))","if critical:a.append(F(tau-1,3))"),
    (7,"d*s+F(1+tau,2)","q*s+F(1+tau,2)"),
    (8,"(g,border(q,p,g,N)) for g in roots","(g,border(q,p,g,N)) for g in roots[:1]"),
    (8,"any(p%a==0 for a in range(2,p) if a*a<=p)","False"),
    (8,"elif z!=found:insert(red(z+(p-1)*found))","elif z!=found:insert(red(z+p*found))"),
    (8,"piv[j]=buf.translate(tab[pow(e,p-2,p)])","piv[j]=buf.translate(tab[1])"),
    (8,"for r in row:\n                insert","for r in row[1:]:\n                insert"),
    (9,"a=min(a+1,2*a)","a=min(a+2,2*a)"),
    (9,"L=2*L+1","L=2*L-1"),
    (9,"3*e*e-1-D.get(2,0)","3*e*e+1-D.get(2,0)"),
    (9,"(18*e-12)*D.get(j-1,0)","(18*e-10)*D.get(j-1,0)"),
    (9,"h.append(z*pow(2*j-1,","h.append(z*pow(2*j+1,"),

    (0,'(1-2*d)*g*g-6*g+3','(1-2*d)*g*g-5*g+3'),
    (0,'for g in range(1, p) if','for g in range(5, p) if'),
    (0,'(k-1)*s+3*(k == 1)','(k+1)*s+3*(k == 1)'),
    (0,'6*c[k-j] if j < k','4*c[k-j] if j < k'),
    (0,'z += 2*(k-1)','z += (k-1)'),
    (0,'b = 3*(g-1)*','b = 3*(g+1)*'),
    (0,'y[k][h] = -base*iv','y[k][h] = base*iv'),
    (0,'for h in range(n):\n            base','for h in range(1,n):\n            base'),
    (0,'(1+(h != j))*','(1+(h == j))*'),
    (0,'+3*y[i][h]*y[v][j]','+2*y[i][h]*y[v][j]'),
    (0,'val -= 6*','val -= 5*'),
    (0,'return u-flag*p','return u+flag*p'),
    (0,'u = x-quotient*p','u = x-quotient*(p-1)'),
    (0,'for row in rows:\n','for row in rows[1:]:\n'),
    (0,'range(n), order-2','range(n-1), order-2'),
    (0,'d-q, order, p) for g in roots','d-q, order-1, p) for g in roots'),
    (0,'p) for g in roots]','p) for g in roots[:1]]'),
    (1,'abs(a.numerator), a.denominator','abs(a.numerator), 1'),
    (1,'bit_length()-(k & -k)','bit_length()+(k & -k)'),
    (1,'max(ord2(i+1)','max(ord2(i)'),
    (1,'F(tau-1, 4)','F(tau-1, 3)'),
    (1,'F(tau-3, 2)','F(tau-2, 2)'),
    (1,'d*slope+F(1+tau, 2)','q*slope+F(1+tau, 2)'),
    (2,'-6*(i+1), (2*i-1)','-6*(i-1), (2*i-1)'),
    (2,'4*i*j+i+j-2','4*i*j+i-j-2'),
    (2,'F(-5-2*e)','F(-4-2*e)'),
    (2,'F(1, 2)-e]','F(1, 2)+e]'),
    (2,'a.append(choices[0][0]-ord2','a.append(choices[0][0]+ord2'),
    (2,'-3*yy+6*ya','-2*yy+6*ya'),
    (2,'-3*y.get(k, 0)+3*e','+3*y.get(k, 0)+3*e'),
    (3,'a.append(F(rhs, 2*k-1))','a.append(F(rhs, 2*k+1))'),
    (4,'(1-2*d+i)*pairs-6*mix','(1-2*d-i)*pairs-6*mix'),
    (4,'+3*top)/(2*(m-i))','+3*top)/(2*(m+i))'),
    (4,'u = 3*(h-1)/(m-1)','u = 3*(h+1)/(m-1)'),
    (4,'*u*u-6*u+3)/(4*d)','*u*u-6*u-3)/(4*d)'),
    (5,'return 1 ^ sq(e)','return sq(e)'),
    (5,'(1 ^ sq(e)) ^ delta.get(2, 0)','(1 ^ sq(e)) ^ delta.get(3, 0)'),
    (5,'sq(tree(n//2, e, delta, sq))','tree(n//2, e, delta, sq)'),
    (5,'delta.get(n-1, 0) if n % 2','delta.get(n+1, 0) if n % 2'),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    path = Path(__file__)
    data = path.read_bytes()
    need(not data.startswith(bytes([239,187,191])) and b'\r' not in data and data.endswith(b'\n'), 'encoding')
    need(max(map(len,data.splitlines()))<=240,'width')
    full = data.decode('utf-8')
    src = full.split('# END PRODUCTION',1)[0]
    tr = ast.parse(full, feature_version=(3,9))
    for a in ast.walk(tr):
        need(not isinstance(a,ast.Assert) and type(a).__name__ != 'Match','syntax profile')
        need(not isinstance(a,ast.Constant) or not isinstance(a.value,float),'no float')
        need(not isinstance(a,ast.Attribute) or a.attr!='bit_count','no 3.10 methods')
        if isinstance(a,ast.BinOp) and isinstance(a.op,ast.Pow):
            need(not isinstance(a.right,ast.UnaryOp) or not isinstance(a.right.op,ast.USub),'no negative exponents')
    groups = [check_rank,check_tilt,check_prices,check_joint,check_reverse,check_tree,check_layer,check_low,check_border,check_extinction]
    for check in groups:
        check(globals())
    for idx,old,new in MUT:
        need(src.count(old) == 1 and old != new, 'anchor: '+old)
        env={}
        exec(compile(src.replace(old,new),'<variant>','exec'),env)
        try:
            groups[idx](env)
        except Refute:
            continue
        except ValueError as ex:
            if str(ex) == 'no strict separation':
                continue
            raise
        raise Refute('survived: '+old)
    print('jc2_2pow semantic source mutants rejected:',len(MUT))
    print('two endpoint clocks | factorial residues | nonzero integral low block | quadratic defect | genuine penultimate row')
    for g,steps in patches(18,73,5):
        need(steps[-1][0]==20349 and steps[-1][-1]==0,'finite characteristic-zero lifting witness')
        print('q=18 p=73 g=%s: %s'%(g,steps))
    print('PASS | hypotheses: necessary polynomial only, not JC2')


if __name__ == '__main__':
    main()
