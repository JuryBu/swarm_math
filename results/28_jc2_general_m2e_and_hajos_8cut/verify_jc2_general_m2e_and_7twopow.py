# -*- coding: utf-8 -*-
"""jc2_m2e independent arithmetic checks. No third-party imports."""
import ast
import itertools
import math
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys


class CheckError(RuntimeError):
    pass


def need(condition, tag):
    if not condition:
        raise CheckError(tag)


# CORE BEGIN
def val(num):
    z = F(num)
    if not z:
        return 1000000
    a, b = z.numerator, z.denominator
    return (a & -a).bit_length() - (b & -b).bit_length()


def residue(z, modulus):
    z = F(z)
    return z.numerator * pow(z.denominator, -1, modulus) % modulus


def bottom(n):
    c = [F(-1)]
    for k in range(1, n + 1):
        conv = sum(c[t] * c[k-t] for t in range(1, k))
        c.append(F(3 * (k == 1) + (k-1)*conv, 2*k-1))
    return c


def linear(i, c):
    a = []
    for u in range(len(c)):
        k = i + u
        prefix = sum(c[u-j]*a[j] for j in range(u))
        a.append(F(6*c[u] + 3*(u == 0) + 2*(k-1)*prefix, 2*k-1))
    return a


def jet(i, j, c):
    a, b = linear(i, c), linear(j, c)
    s = 1 + (i != j)
    h = []
    for u in range(len(c)):
        k = i + j + u
        tail = sum(c[u-v]*h[v] for v in range(u))
        conv = sum(a[v]*b[u-v] for v in range(u+1))
        expr = (k-1)*conv + 3*(a[u] + b[u]) - 3*(u == 0)
        h.append(F(2*(k-1)*tail + s*expr, 2*k-1))
    return h


def direct(i, j):
    if i == j:
        return F(-6*(i+1), (2*i-1)*(4*i-1))
    return F(-6*(4*i*j+i+j-2), (2*i-1)*(2*j-1)*(2*i+2*j-1))


def mixedstep(i, j):
    k = i+j+1
    ai, aj = F(-3, 2*i-1), F(-3, 2*j-1)
    si = F(18*(i-1), (2*i-1)*(2*i+1))
    sj = F(18*(j-1), (2*j-1)*(2*j+1))
    top = 6*(k-1)*direct(i,j) + 2*(k-1)*(ai*sj+aj*si) + 6*(si+sj)
    return top/(2*k-1)


def rowdiff(h, u):
    return h[u] - 2*h[u-1]


def D(q, k):
    return q+k-1 + 2*q*(q+2*k)


def lattice(m, n, t):
    return 5*m+t + 2*m*(m+2*t)*n


def leg(k):
    return k - bin(k).count("1")


def prefix_bounds(m, e, k):
    n = 1 << e
    q = m*n
    J = (2*q).bit_length()-1
    s = max(F(J-1,4), F(J-3,2), F(0))
    upper = (2*q-1)*s + F(J+1,2)
    lower = 5+2*k*(e+2)+2*leg(k)
    return lower, upper


def critical_gap2(e, k, j, bits, hv, vp):
    # twice the exact value of a summand relative to the direct new term
    gain = leg(k)-leg(k-j)
    return 2*(hv-2-vp+gain) + j*(2*e-1) + bits


def eeweight(q,k,a):
    return math.comb(k,a)*(1+F(8*a*(k-a),D(q,k)))


def moment_row(q,n):
    end = q+n-1
    rows = {}
    for i in range(q,end+1):
        for j in range(i,end+1):
            c = 2*((2*i-1)*(j+1)+(i!=j)*(2*j-1)*(i+1))
            rows.setdefault(i+j,{})[i,j] = c
    return rows


def orderkey(M):
    return -sum(i*i for i in M), M


def cubic(q,n):
    echelon, extra = {}, set()
    for rel in moment_row(q,n).values():
        for t in range(q,q+n):
            row = {tuple(sorted(ij+(t,))):x for ij,x in rel.items()}
            while row:
                m = max(row,key=orderkey)
                x = row[m]
                if m not in echelon:
                    echelon[m] = {h:F(z,x) for h,z in row.items()}
                    if min(m[1]-m[0],m[2]-m[1]) >= 2:
                        extra.add(tuple(i-q for i in m))
                    break
                for h,y in echelon[m].items():
                    z = row.get(h,0)-x*y
                    if z:
                        row[h] = z
                    else:
                        row.pop(h,None)
    return len(echelon),extra


def allowed(n):
    # bits b=0,...,4 record selections at distances 1,...,5 before the current bit.
    @lru_cache(None)
    def run(left,state):
        if left == 0:
            return 1
        shift = (state << 1) & 31
        count = run(left-1,shift)
        near = state & 1
        gap22 = (state & 2) and (state & 8)
        gap23 = (state & 4) and (state & 16)
        gap32 = (state & 2) and (state & 16)
        if not (near or gap22 or gap23 or gap32):
            count += run(left-1,shift+1)
        return count
    return run(n,0)


def mul(A,B):
    ans = set()
    for x,y in A:
        for i,j in B:
            ans.symmetric_difference_update({(x+i,y+j)})
    return ans


def deriv(A, axis):
    return {(i-(axis==0),j-(axis==1)) for i,j in A if (i,j)[axis]%2}


def cart(A,axis):
    return {(x//2,y//2) for x,y in A if (x%2,y%2)==((1,0) if axis==0 else (0,1))}


def mondello(f,g):
    fx,fy = deriv(f,0),deriv(f,1)
    gx,gy = deriv(g,0),deriv(g,1)
    jac = mul(fx,gy)^mul(fy,gx)
    cx = cart(mul(f,gx),0)
    cy = cart(mul(f,gy)^{(1,0)},1)
    return jac, deriv(cy,0)^deriv(cx,1)


def point(poly,x,y):
    return sum((x**i)*(y**j) for i,j in poly)%2


def exact_tail(n):
    # Q[b]/(4b^2-3), H(t)=P+1; conjugate roots handled at once.
    def prod(v,w):
        return (v[0]*w[0]+F(3,4)*v[1]*w[1],v[0]*w[1]+v[1]*w[0])
    h = [(F(0),F(0)),(F(3),F(-3))]
    for k in range(2,n+1):
        terms = [prod(h[t],h[k-t]) for t in range(1,k)]
        bH = prod((0,1),h[k-1])
        out = tuple(((k-1)*sum(t[i] for t in terms)+6*bH[i]-F(9,4)*(k==2 and i==0))/(2*k-1) for i in (0,1))
        h.append(out)
    return h
def pmul(p,r):
    a,b=p
    u,v=r
    return (a*u+2*b*v, a*v+b*u)


def psum(terms):
    a,b=0,0
    for i,(u,v) in terms:
        a+=i*u
        b+=i*v
    return F(a),F(b)


def pure_clock(q,x,y,values=False):
    c=bottom(q-1)
    one=(F(1),F(0))
    zero=(F(0),F(0))
    b=[one,y,x]
    aa,hh=[],[]
    errs=[]
    target=one
    for h in range(q):
        if h>=3:
            b.append(zero)
        j=q+h
        a=psum([(2*(j-1)*c[t],aa[h-t]) for t in range(1,h+1)]
               +[(6*c[t]+3*(t==0),b[h-t]) for t in range(h+1)])
        a=psum([(F(1,2*j-1),a)])
        aa.append(a)
        K=2*q+h
        rr=psum([(2*(K-1)*c[t],hh[h-t]) for t in range(1,h+1)]
                +[(K-1,pmul(aa[t],aa[h-t])) for t in range(h+1)]
                +[(6,pmul(b[t],aa[h-t])) for t in range(h+1)]
                +[(-3,pmul(b[t],b[h-t])) for t in range(h+1)])
        rr=psum([(F(1,2*K-1),rr)])
        if h>=3:
            b[h]=psum([(-1/direct(q,q+h),rr)])
            aa[h]=psum([(1,a),(F(-3,2*j-1),b[h])])
            rr=zero
        hh.append(rr)
        k,odd=divmod(h,2)
        if odd==0 and k:
            target=psum([(F(1,k),pmul(target,x))])
        expected=pmul(target,y) if odd else target
        delta=psum([(1,b[h]),(-1,expected)])
        ve=min(2*val(delta[0]),1+2*val(delta[1]))
        vt=min(2*val(expected[0]),1+2*val(expected[1]))
        errs.append(ve-vt if delta!=zero else None)
    return b if values else errs

def quart(q,n):
    rows = moment_row(q,n)
    stream = {}
    for x,y in itertools.combinations_with_replacement(range(q,q+n),2):
        for wt,row in rows.items():
            stream.setdefault(wt+x+y,[]).append((x,y,row))
    extra=set()
    rank=0
    for block in stream.values():
        piv={}
        for x,y,quad in block:
            rr={tuple(sorted(p+(x,y))):a for p,a in quad.items()}
            while rr:
                m=max(rr,key=orderkey)
                a=rr[m]
                if m not in piv:
                    piv[m]={p:F(b,a) for p,b in rr.items()}
                    break
                for p,b in piv[m].items():
                    z=rr.get(p,0)-a*b
                    if z:
                        rr[p]=z
                    else:
                        rr.pop(p,None)
        rank+=len(piv)
        for p in piv:
            if all(p[i+1]-p[i]>=2 for i in range(3)) and all(p[i+2]-p[i]>=6 for i in (0,1)):
                extra.add(tuple(a-q for a in p))
    return rank,extra


def mask_hist(n,forbid):
    bylast=[[] for _ in range(n)]
    for p in forbid:
        bylast[max(p)].append(sum(1<<i for i in p))
    histogram=[0]*(n+1)
    def visit(t,seen,k):
        if t==n:
            histogram[k]+=1
            return
        visit(t+1,seen,k)
        nxt=seen+(1<<t)
        if not any(nxt & f == f for f in bylast[t]):
            visit(t+1,nxt,k+1)
    visit(0,0,0)
    return tuple(histogram)


# CORE END


def verify_jets():
    need(residue(F(3,5),8)==7,"odd-denominator residue")
    c = bottom(6)
    need(c[:4] == [F(-1),F(3),F(3),F(36,5)], "unforced coefficients")
    a = linear(8,c)
    need(a[:2]==[F(-1,5),F(42,85)], "linear rows")
    for i in range(8,24):
        for j in range(i,26):
            h = jet(i,j,c[:3])
            need(h[0]==direct(i,j), "polarized quadratic diagonal/mixed")
            if i!=j:
                need(h[1]==mixedstep(i,j), "polarized derivative")
    # Compute the full original formal equation for two symmetric polarizations.
    def solve(Y,end):
        p = [F(-1)]
        for k in range(1,end+1):
            yy = sum(Y.get(i,0)*Y.get(k-i,0) for i in Y)
            yp = sum(Y[i]*p[k-i] for i in Y if i<k)
            pp = sum(p[i]*p[k-i] for i in range(1,k))
            p.append(F((k-1)*pp + 6*yp-3*yy-3*Y.get(k,0)+3*(k==1),2*k-1))
        return p
    i,j = 6,8
    inputs = ({i:1,j:1},{i:1},{j:1},{})
    p = [solve(y,17) for y in inputs]
    for n in range(3):
        k=i+j+n
        need(p[0][k]-p[1][k]-p[2][k]+p[3][k]==jet(i,j,c)[n],"original eq")
    for i in range(32,64):
        for j0 in range(32,64):
            j = j0+32
            if i%2:
                continue
            if j%2==0:
                both=jet(i,j,c[:3])
                need(val(both[1])>=3 and val(both[2])>=3,"all even shifts")
            if (i+j)%8 not in (0,1):
                continue
            h = jet(i,j,c[:3])
            if j%2:
                need(val(rowdiff(h,1))>=5, "EO corrected first shift")
            else:
                need(val(h[2])>=4 and val(rowdiff(h,2))>=5, "EE corrected second shift")
        if i%2==0:
            hh=jet(i,i,c[:3])
            need(val(hh[1])>=2 and val(hh[2])>=3,"all diagonal shifts")
        if i%4==0:
            h = jet(i,i,c[:3])
            need(val(h[2])>=3 and val(rowdiff(h,2))>=4, "EE diagonal")


def verify_clock():
    for m in (3,5,7,9,11,15,17):
        for e in range(2,8):
            n = 1<<e
            for k in range(2,m*n//2):
                if (k-1)%n:
                    need(val(D(m*n,k))==val(k-1), "ordinary")
                else:
                    need(D(m*n,k)==n*lattice(m,n,(k-1)//n), "all lattice")
    for e in range(2,9):
        n=1<<e
        for k in range(1,32):
            need(leg(k)==val(math.factorial(k)), "Legendre")
        need([val(lattice(7,n,t)) for t in (1,2,3)]==[2,0,1],"m7 walls")
        q=7*n
        # Certified mod 4 representatives at k=N and k=N+1.
        need(residue(2*direct(q+n,q+n)/direct(q,q+2*n),4)==1,"central ratio")
        need(residue(F(math.comb(n,n//2),2),4)==3, "central binomial unit")
        for a in (0,n//2,n):
            b=n-a
            need(residue(direct(q+2*a,q+2*b+1)/2,4)==1,"odd precision")
        need(residue(direct(q+1,q+2*n+1)/8,4)==3, "new endpoint odd")
        need(residue(direct(q+n+1,q+n+1)/4,4)==3,"new center odd")
        odd0 = mixedstep(q,q+2*n+1)/4
        oddn = mixedstep(q+2*n,q+1)/4
        oddc = mixedstep(q+n,q+n+1)/4
        need(residue(odd0+oddn+2*oddc,4)==0,"EO pair precision")
        need(prefix_bounds(7,e,7*n//2-1)[0]>prefix_bounds(7,e,1)[1],"m7 contradiction")
        for m in (3,9):
            t=1 if m==3 else 3
            k=t*n+1
            wc=val(lattice(m,n,t))
            if wc>=4:
                need(val(eeweight(m*n,k,1))==3+val(t)-wc,"negative-price component")
    pairs=[prefix_bounds(3,e,1<<e) for e in range(2,11)]
    need([x>y for x,y in pairs]==[True]*8+[False],"m3 exact range")
    need(pairs[7]==(12291,12290) and pairs[8]==(26627,27650),"strict edge")
    for e in range(2,7):
        n=1<<e
        q=5*n
        for k in range(2,q//2):
            w=val(D(q,k))
            for j in range(1,k+1):
                for bits in (0,1,2):
                    # Bounds here already include the central-binomial compensation.
                    hv=2
                    if j==1 and (k-1)%n==0:
                        hv=(4,4,3)[bits]
                    g=critical_gap2(e,k,j,bits,hv,w)
                    need(g>0,"critical non-EE gap")
            need(2+w+F(k*(1-2*e),2)-leg(k)<0,"even target negative")
    for e in range(2,6):
        n=1<<e
        q=7*n
        for k in range(2,q//2):
            w=val(D(q,k))
            for j in range(1,k+1):
                for bits in (0,1,2):
                    hv=2
                    if j==1:
                        if (k-1)%n==0:
                            hv=(5,5,3)[bits]
                        elif bits==0:
                            hv=3
                    gap=critical_gap2(e,k,j,bits,hv,w)
                    if k==n+1 and j==1 and bits==2:
                        need(gap==-1 and (1<<(n-1))%2==0,"m7 OO half-step cancellation")
                    else:
                        need(gap>=(2 if k<=n else 1),"m7 recovered gap")
    need(prefix_bounds(9,2,12)==(121,110) and prefix_bounds(9,3,24)==(289,290),"m9 prefix")
    need(critical_gap2(2,5,1,1,2,3)==-2, "raw vs corrected failure")
    need(critical_gap2(2,5,1,1,4,3)==2,"raw vs corrected recovery")


def verify_finite(small=False):
    targets = {22:(770,46,6136),26:(1118,58,32806),28:(1316,64,75848),30:(1530,70,175366)}
    if small:
        targets = {22:targets[22]}
    for q,(rk,total,bound) in targets.items():
        n=q-2
        rows=moment_row(q,n)
        # Polarize the original coefficient, AFTER 3 B=(1-2 theta)A.
        for (s,row) in rows.items():
            b=0
            for i in range(q,q+n):
                j=s-i
                if q<=j<q+n:
                    b+=3*(1-s)-6*(1-2*i)+(1-2*i)*(1-2*j)
            need(sum(row.values())==b,"original product")
        rank,extra=cubic(q,n)
        shapes={(i,i+x,i+x+y) for x,y in ((2,2),(2,3),(3,2)) for i in range(n-x-y)}
        need(rank==rk and len(extra)==total and extra==shapes,"exact cubic pivots")
        need(allowed(n)==bound,"finite-state quotient")
    if not small:
        masks=range(1<<12)
        def legal(s):
            a=[i for i in range(12) if s&(1<<i)]
            return all(y-x>=2 for x,y in zip(a,a[1:])) and all(z-x>=6 for x,y,z in zip(a,a[1:],a[2:]))
        need(allowed(12)==sum(map(legal,masks)),"independent mask count")


def verify_controls():
    f={(1,0),(2,1),(4,0),(6,2)}
    g={(0,1),(5,0),(6,1),(7,2),(8,3)}
    need(point({(1,0)},1,0)==1,"point coordinate")
    jac,dc=mondello(f,g)
    need(jac=={(0,0)} and dc=={(0,0),(3,0),(4,1)},"Mondello two-form")
    need(all((point(f,x,y),point(g,x,y))==(0,1) for x,y in ((0,1),(1,0),(1,1))),"true fiber")
    need(mondello({(1,0),(0,2)},{(0,1)})==({(0,0)},set()), "shear")
    need(exact_tail(14)[2:]==[(0,0)]*13,"exact zero-tail pair")
    # Two independent test vectors catch orientation/axis mutations even in characteristic 2.
    need(deriv({(1,3),(0,1)},0)=={(0,3)}, "partial x")
    need(cart({(3,2),(2,3)},0)=={(1,1)},"Cartier x")
    need(cart({(5,2),(2,5)},1)=={(1,2)},"Cartier y")


def verify_series():
    q=7
    seed=[(F(1),0),(0,F(1)),(0,F(1,4))]
    actual=pure_clock(q,seed[2],seed[1],True)
    for h in range(3,q):
        terms=[]
        for i in range(h):
            for j in range(i,min(h-1,h-i)+1):
                a,b=seed[i]
                u,v=seed[j]
                coef=jet(q+i,q+j,bottom(h-i-j))[-1]
                terms.append((coef,(a*u+2*v*b,u*b+v*a)))
        z=tuple(-sum(c*t[j] for c,t in terms)/direct(q,q+h) for j in (0,1))
        seed.append(z)
    need(actual==seed,"aggregate vs independent polarized response")
    for m in (5,7):
        for n in (4,8):
            for deep in (False,True):
                x=(0,F(1,n)) if deep else (F(1,4*n),0)
                y=(0,F(1)) if deep else (F(1,2),0)
                er=pure_clock(m*n,x,y)
                need(all(u is not None and u>0 for u in er[3:]),"pure quadratic solution")
                need(er[2*(n+1)]==(6 if n==4 else 8),"independent first resonance digits")


def verify_quart():
    rank,extra=quart(22,20)
    patterns=[(2,4,2),(2,4,3),(2,5,2),(3,3,3),(3,3,4),(3,4,2),(4,2,4),(4,3,3)]
    want={(i,i+a,i+a+b,i+a+b+c) for a,b,c in patterns for i in range(20-a-b-c)}
    need(rank==7070 and extra==want and len(extra)==86,"exact quartic pivots")
    bans={(i,i+1) for i in range(19)}
    bans.update(cubic(22,20)[1])
    hist=mask_hist(20,bans|extra)
    need(hist[:7]==(1,20,171,770,1785,1778,391) and sum(hist)==4916,"quartic quotient")


def verify_qsmall():
    rank,ex=quart(22,10)
    need((rank,len(ex))==(715, 6),"small quartic")
    need(mask_hist(4,{(0,1),(1,2,3)})==(1,4,5,1,0),"four-bit candidates")


def verify_all():
    verify_jets()
    verify_clock()
    verify_finite()
    verify_controls()
    verify_series()
    verify_qsmall()
    verify_quart()




MUTATIONS = [
    ('jets', ''.join(('3 * (', 'k == ', '1)')), ''.join(('2 * (', 'k == ', '1)'))),
    ('jets', ''.join(('(k-1)', '*conv', ', 2*k', '-1')), ''.join(('(k+1)', '*conv', ', 2*k', '-1'))),
    ('jets', ''.join(('6*c[u', '] + 3', '*')), ''.join(('8*c[u', '] + 3', '*'))),
    ('jets', ''.join(('2*(k-', '1)*pr', 'efix')), ''.join(('2*k*p', 'refix'))),
    ('jets', ''.join(('s = 1', ' + (i', ' != j', ')')), ''.join(('s = 1', ' + (i', ' == j', ')'))),
    ('jets', ''.join(('c[u-v', ']*h[v', ']')), ''.join(('c[u-v', ']*h[v', ']*2'))),
    ('jets', ''.join(('a[v]*', 'b[u-v', ']')), ''.join(('a[v]*', 'b[u-v', ']*2'))),
    ('jets', ''.join(('(k-1)', '*conv', ' + 3*')), ''.join(('(k+1)', '*conv', ' + 3*'))),
    ('jets', ''.join(('s*exp', 'r, 2*', 'k-1')), ''.join(('s*exp', 'r, 2*', 'k+1'))),
    ('jets', ''.join(('-6*(i', '+1), ', '(2*i-', '1)')), ''.join(('-6*(i', '+2), ', '(2*i-', '1)'))),
    ('jets', ''.join(('4*i*j', '+i+j-', '2')), ''.join(('4*i*j', '+i+j+', '2'))),
    ('jets', ''.join(('F(18*', '(i-1)')), ''.join(('F(18*', '(i+1)'))),
    ('jets', ''.join(('F(18*', '(j-1)')), ''.join(('F(18*', '(j+1)'))),
    ('jets', ''.join(('6*(si', '+sj)')), ''.join(('8*(si', '+sj)'))),
    ('jets', ''.join(('h[u] ', '- 2*h', '[u-1]')), ''.join(('h[u] ', '- h[u', '-1]'))),
    ('jets', ''.join(('retur', 'n z.n', 'umera', 'tor *', ' pow')), ''.join(('retur', 'n (z.', 'numer', 'ator+', '1) * ', 'pow'))),
    ('clock', ''.join(('q+k-1', ' +')), ''.join(('q+k+1', ' +'))),
    ('clock', ''.join(('2*q*(', 'q+2*k', ')')), ''.join(('2*q*(', 'q+4*k', ')'))),
    ('clock', ''.join(('5*m+t', ' +')), ''.join(('3*m+t', ' +'))),
    ('clock', ''.join(('2*m*(', 'm+2*t', ')*n')), ''.join(('2*m*(', 'm+t)*', 'n'))),
    ('clock', ''.join(('k - b', 'in(k)')), ''.join(('k + b', 'in(k)'))),
    ('clock', ''.join(('J = (', '2*q).', 'bit_l', 'ength', '()-1')), ''.join(('J = (', '2*q).', 'bit_l', 'ength', '()'))),
    ('clock', ''.join(('F(J-3', ',2)')), ''.join(('F(J-2', ',2)'))),
    ('clock', ''.join(('(2*q-', '1)*s')), ''.join(('(2*q+', '1)*s'))),
    ('clock', ''.join(('5+2*k', '*(e+2', ')')), ''.join(('3+2*k', '*(e+2', ')'))),
    ('clock', ''.join(('2*(hv', '-2-vp', '+gain', ')')), ''.join(('2*(hv', '-1-vp', '+gain', ')'))),
    ('clock', ''.join(('j*(2*', 'e-1) ', '+ bit', 's')), ''.join(('j*(2*', 'e+1) ', '+ bit', 's'))),
    ('clock', ''.join(('F(8*a', '*(k-a', ')')), ''.join(('F(16*', 'a*(k-', 'a)'))),
    ('clock', ''.join(('retur', 'n (a ', '& -a)', '.bit_', 'lengt', 'h() -', ' (b &', ' -b).', 'bit_l', 'ength', '()')), ''.join(('retur', 'n (a ', '& -a)', '.bit_', 'lengt', 'h() +', ' (b &', ' -b).', 'bit_l', 'ength', '()'))),
    ('finite', ''.join(('2*((2', '*i-1)', '*(j+1', ')')), ''.join(('2*((2', '*i+1)', '*(j+1', ')'))),
    ('finite', ''.join(('(i!=j', ')*(2*', 'j-1)')), ''.join(('(i==j', ')*(2*', 'j-1)'))),
    ('finite', ''.join(('end =', ' q+n-', '1')), ''.join(('end =', ' q+n-', '2'))),
    ('finite', ''.join(('retur', 'n -su', 'm(i*i')), ''.join(('retur', 'n sum', '(i*i'))),
    ('finite', ''.join(('tuple', '(sort', 'ed(ij', '+(t,)', '))')), ''.join(('tuple', '(sort', 'ed(ij', '+(t+1', ',)))'))),
    ('finite', ''.join(('if mi', 'n(m[1', ']-m[0', '],m[2', ']-m[1', ']) >=', ' 2:')), ''.join(('if mi', 'n(m[1', ']-m[0', '],m[2', ']-m[1', ']) > ', '2:'))),
    ('finite', ''.join(('state', ' << 1')), ''.join(('state', ' << 2'))),
    ('finite', ''.join(('near ', '= sta', 'te & ', '1')), ''.join(('near ', '= sta', 'te & ', '2'))),
    ('finite', ''.join(('and (', 'state', ' & 8)')), ''.join(('and (', 'state', ' & 4)'))),
    ('finite', ''.join(('gap23', ' = (s', 'tate ', '& 4)')), ''.join(('gap23', ' = (s', 'tate ', '& 8)'))),
    ('finite', ''.join(('gap32', ' = (s', 'tate ', '& 2)')), ''.join(('gap32', ' = (s', 'tate ', '& 4)'))),
    ('finite', ''.join(('count', ' += r', 'un(le', 'ft-1,', 'shift', '+1)')), ''.join(('count', ' += r', 'un(le', 'ft-1,', 'shift', ')'))),
    ('controls', ''.join(('(x+i,', 'y+j)')), ''.join(('(x+i+', '1,y+j', ')'))),
    ('controls', ''.join(('(i-(a', 'xis==', '0),j-', '(axis', '==1))')), ''.join(('(i-(a', 'xis==', '1),j-', '(axis', '==0))'))),
    ('controls', ''.join(('if (i', ',j)[a', 'xis]%', '2')), ''.join(('if (j', ',i)[a', 'xis]%', '2'))),
    ('controls', ''.join(('for x', ',y in', ' A if', ' (x%2', ',y%2)')), ''.join(('for x', ',y in', ' A if', ' (y%2', ',x%2)'))),
    ('controls', ''.join(('jac =', ' mul(', 'fx,gy', ')^mul', '(fy,g', 'x)')), ''.join(('jac =', ' mul(', 'fx,gx', ')^mul', '(fy,g', 'y)'))),
    ('controls', ''.join(('cx = ', 'cart(', 'mul(f', ',gx),', '0)')), ''.join(('cx = ', 'cart(', 'mul(f', ',gy),', '0)'))),
    ('controls', ''.join(('cy = ', 'cart(', 'mul(f', ',gy)^', '{(1,0', ')},1)')), ''.join(('cy = ', 'cart(', 'mul(f', ',gx)^', '{(1,0', ')},1)'))),
    ('controls', ''.join(('(x**i', ')*(y*', '*j)')), ''.join(('(x**j', ')*(y*', '*i)'))),
    ('controls', ''.join(('v[0]*', 'w[0]+', 'F(3,4', ')')), ''.join(('v[0]*', 'w[0]+', 'F(1,4', ')'))),
    ('controls', ''.join(('v[0]*', 'w[1]+', 'v[1]*', 'w[0]')), ''.join(('v[0]*', 'w[1]-', 'v[1]*', 'w[0]'))),
    ('controls', ''.join(('(F(3)', ',F(-3', '))')), ''.join(('(F(3)', ',F(3)', ')'))),
    ('controls', ''.join(('6*bH[', 'i]-F(', '9,4)')), ''.join(('4*bH[', 'i]-F(', '9,4)'))),
    ('series', ''.join(('F(-3,', '2*j-1', '),b[h', ']')), ''.join(('F(-1,', '2*j-1', '),b[h', ']'))),
    ('series', ''.join(('(-3,p', 'mul(b', '[t]')), ''.join(('(-1,p', 'mul(b', '[t]'))),
    ('series', ''.join(('(K-1,', 'pmul(', 'aa[t]')), ''.join(('(K+1,', 'pmul(', 'aa[t]'))),
    ('series', ''.join(('2*(K-', '1)*c[', 't]')), ''.join(('2*(K+', '1)*c[', 't]'))),
    ('series', ''.join(('6*c[t', ']+3*(', 't==0)')), ''.join(('6*c[t', ']+5*(', 't==0)'))),
    ('series', ''.join(('a+=i*', 'u')), ''.join(('a-=i*', 'u'))),
    ('series', ''.join(('a*v+b', '*u')), ''.join(('a*v-b', '*u'))),
    ('series', ''.join(('a*u+2', '*b*v')), ''.join(('a*u+3', '*b*v'))),
    ('qsmall', ''.join(('seen+', '(1<<t', ')')), ''.join(('seen+', '(2<<t', ')'))),
    ('qsmall', ''.join(('bylas', 't[max', '(p)]')), ''.join(('bylas', 't[min', '(p)]'))),
    ('qsmall', ''.join(('p[i+2', ']-p[i', ']>=6')), ''.join(('p[i+2', ']-p[i', ']>=5'))),
    ('qsmall', ''.join(('rank+', '=len(', 'piv)')), ''.join(('rank+', '=2*le', 'n(piv', ')'))),
    ('qsmall', ''.join(('p+(x,', 'y)')), ''.join(('p+(x,', 'x)'))),
    ('qsmall', ''.join(('wt+x+', 'y')), ''.join(('wt+x-', 'y'))),
]


def mutation_suite(src):
    first = src.index("# CORE " + "BEGIN")
    last = src.index("# CORE " + "END")
    core = src[first:last]
    used = set()
    for group,old,new in MUTATIONS:
        need(old not in used and src.count(old)==1 and core.count(old)==1,"unique production locus: "+old)
        used.add(old)
        # Keep the reference tests untouched. An unexpected exception is NOT a killed mutant.
        ns = dict(globals())
        exec(compile(core.replace(old,new),"<production mutant>","exec"),ns)
        name = "verify_"+group
        original = globals()[name]
        probe = type(original)(original.__code__,ns,original.__name__,original.__defaults__)
        try:
            if group=="finite":
                probe(True)
            else:
                probe()
        except CheckError:
            continue
        raise CheckError("survived: "+old)
    return len(used)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes()
    need(b"\r" not in raw and not raw.startswith(b"\xef\xbb\xbf") and max(map(len,raw.splitlines()))<=240,"source bytes")
    src=raw.decode("utf-8")
    for n in ast.walk(ast.parse(src,feature_version=9)):
        need(not isinstance(n,ast.Assert) and type(n).__name__!="Match","AST syntax")
        need(not (isinstance(n,ast.Attribute) and n.attr=="bit_count"),"3.9 API")
        need(not (isinstance(n,ast.Constant) and isinstance(n.value,float)),"zero float")
        need(not (isinstance(n,ast.BinOp) and isinstance(n.op,ast.Pow) and isinstance(n.right,ast.UnaryOp)),"negative power")
    verify_all()
    num=mutation_suite(src)
    print("jc2_m2e | endpoint 7*2^e: mod4; 3*2^e: prefix e=2..9")
    print("critical 5,7 times 2^e: exact adjacent-row cancellation; second-top collision")
    print("q=22,26,28,30: cubic pivots=770,1118,1316,1530; one-branch bounds=6136,32806,75848,175366; q22 quartic=4916")
    print("Mondello Cartier and exact zero tail: PASS | production mutations: %d/%d"%(num,num))


if __name__=="__main__":
    main()
