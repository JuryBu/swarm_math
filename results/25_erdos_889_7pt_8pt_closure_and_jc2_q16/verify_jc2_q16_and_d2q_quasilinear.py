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
MUT = [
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
    groups = [check_rank,check_tilt,check_prices,check_joint,check_reverse,check_tree]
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
    print('jc2_q16_ql source mutants rejected:',len(MUT))
    for q,p,order,roots,size in [(4,37,3,[30,35],10),(6,31,3,[2,11],35),(8,43,3,[32,36],84),
                                  (10,71,4,[17,50],495),(12,47,4,[19,31],1001),(14,61,4,[27,50],1820)]:
        res = patch(q,p,order)
        need(res == [(g,size,size) for g in roots],'patch table')
        print('q=%s p=%s order=%s roots=%s rank=%s/%s'%(q,p,order,roots,size,size))
    print('q=16: lower>43, upper=34; d=95: u2..u7 valuations -2,-1,-2,-3,-3,-5')
    print('PASS | characteristic zero lift, coefficient equations, tilt, ladders, residue tree')


if __name__ == '__main__':
    main()
