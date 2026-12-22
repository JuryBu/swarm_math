# -*- coding: utf-8 -*-
"""GGV restricted polynomial slice; exact finite regression, not an unbounded solver."""
import ast
import sys
from fractions import Fraction as F
from pathlib import Path


def need(ok, where):
    if not ok:
        raise ArithmeticError(where)


def v(x):
    x = F(x)
    if not x:
        raise ValueError("valuation of zero")
    a, b = abs(x.numerator), x.denominator
    return (a & -a).bit_length() - (b & -b).bit_length()


def bit(x):
    x = F(x)
    need(x.denominator % 2 == 1, "nonintegral residue")
    return x.numerator % 2


def series(b, limit, source=1):
    # H=P+1, so the convolution has no constant term and the pivot is odd.
    h = [F(0)]
    t = [F(b.get(i, 0)) for i in range(limit + 1)]
    for n in range(1, limit + 1):
        hh = sum(h[i] * h[n-i] for i in range(1, n))
        bh = sum(t[i] * h[n-i] for i in range(1, n))
        bb = sum(t[i] * t[n-i] for i in range(1, n))
        h.append(F((n-1)*hh + 6*bh - 3*bb - 3*t[n] + 3*source*(n == 1), 2*n-1))
    return h


def defect(q):
    return F(-6*(q+1), (2*q-1)*(4*q-1))


def check_defect():
    for q in range(2, 17):
        for b in ({}, {1: F(2, 3)}):
            p = []
            for y in (-1, 0, 1):
                t = dict(b)
                t[q] = y
                h = series(t, 2*q)
                p.append(h)
                pp = [F(-1)] + h[1:]
                for k in range(1, 2*q+1):
                    p2 = sum(pp[i]*pp[k-i] for i in range(k+1))
                    tp = sum(t.get(i,0)*pp[k-i] for i in range(k+1))
                    t2 = sum(t.get(i,0)*t.get(k-i,0) for i in range(k+1))
                    e = (1-k)*p2 + pp[k] - 3*(k==1) - 6*tp + 3*t2 - 3*t.get(k,0)
                    need(e == 0, "original formal rows")
            for n in range(1, 2*q + 1):
                got = (p[0][n] - 2*p[1][n] + p[2][n])/2
                need(got == (defect(q) if n == 2*q else 0), "defect")


def d3(d):
    return d - ((d-3) % 4)


def gap(q, w, s):
    return d3(q+w) + s < 2*q


def check_gap():
    for q in range(4, 44):
        for w in range(1, q):
            for s in (2, 4, 6, 8, 16):
                bad = [i for i in range(q, q+w+1) if i % 4 == 3 and i+s >= 2*q]
                raw = [i for i in range(q+w+1) if i % 4 == 3 and i+s >= 2*q]
                need(gap(q, w, s) == (not raw), "pole range")
                need(not gap(q, w, s) or not bad, "pole pass")
        if q % 2:
            need(gap(q, q-1, 2), "odd endpoint")


def one_layer(j, k):
    # r=1, R=x^j and Q=R K_e, so the surviving square has degrees 2 mod 4.
    qbits = (1 << j) * k
    return sqbits(qbits) ^ (1 << (2*j) if j % 4 == 1 else 0)


def sqbits(a):
    return sum(1 << (2*i) for i in range(a.bit_length()) if a & (1 << i))


def check_one():
    for j in range(5, 24, 2):
        for k in range(0, 64, 2):
            ke = sqbits(k)
            z = one_layer(j, ke)
            want = [2*(j+i) for i in range(ke.bit_length()) if ke & (1 << i)]
            if j % 4 == 1:
                want.append(2*j)
            need(z == sum(1 << i for i in want), "mod4 identity")
            need(all(i % 4 == 2 for i in want), "mod4 support")


# Z[theta], theta^2=2. Dense input degrees are small; keep zero polynomials sparse.
def add(*polys):
    a = {}
    for p in polys:
        for i, (x,y) in p.items():
            u,w = a.get(i, (0,0))
            a[i] = u+x,w+y
    return {i:z for i,z in a.items() if z != (0,0)}


def mul(a, b):
    c = {}
    for i,(x,y) in a.items():
        for j,(u,w) in b.items():
            s,t = c.get(i+j, (0,0))
            c[i+j] = s+x*u+2*y*w, t+x*w+y*u
    return add(c)


def scale(p, x, y=0):
    return mul(p, {0:(x,y)})


def eig(p):
    return {i:(i*x,i*y) for i,(x,y) in p.items()}


def part(p, parity):
    return {i:z for i,z in p.items() if i % 2 == parity}


def even_formula(D, B, K, A):
    de, do = part(D,0), part(D,1)
    ke, ko = part(K,0), part(K,1)
    a = part(A,0)
    rhs = add(scale(add(mul(de,de), mul(do,do), scale(de,-1)), 3),
              scale(part(B,0),-6), scale(add(mul(ke,ke),mul(ko,ko)),6))
    return add(rhs, scale(mul(a,add(a,eig(a))),-1))


def odd_prediction(j, po, ko, d):
    shifts = {j+i for i,(x,y) in po.items() if x % 2}
    given = {i for i,(x,y) in ko.items() if i <= d and x % 2}
    return shifts ^ given


def check_half():
    count = 0
    for j in (8, 16, 32):
        for d in range(j, 2*j):
            for m in (1, 3, 5):
                # low mod 2: F=t^m; odd-residue missing at j+m or survives.
                B = add({1:(1,0)}, {m:(1,0)}, {2:(1,1)})
                D = {i:((int(i == 0 or (i & (i-1)) == 0) + 2*((i+1)%3)), 2*(i%3)) for i in range(d+1)}
                C = add(D,B)
                po = {m:(1,0), 1:(2,0)} if m != 1 else {1:(3,0)}
                po[3 if m != 3 else 5] = (4,1)
                ae = {i:(2*(i%3), (i//2)%3) for i in range(0,d+1,2)}
                ae[j] = (1,2)
                A = add(ae,scale(po,0,1))
                ke = add(scale(ae,-1),scale(part(C,0),0,1),{2:(2,2)})
                ko = {i:(2*(i%3) + int(i==j+m),i%2) for i in range(1,d+1,2)}
                K = add(ke,ko)
                U = add(scale(D,-1),scale(K,0,1))
                t = {1:(1,0)}
                h = add(scale(mul(U,add(U,{0:(-1,0)})),3),
                        scale(mul(A,add(A,eig(A),{0:(0,1)})),-1),scale(t,-3))
                delta = add(part(h,0),scale(even_formula(D,B,K,A),-1))
                need(all(x%4 == 0 and y%2 == 0 for x,y in delta.values()), "half even identity")
                ho = part(h,1)
                need(all(x%2 == 0 for x,y in ho.values()), "half odd integral")
                actual = {i for i,(x,y) in ho.items() if y%2}
                need(odd_prediction(j,po,ko,d) == actual, "half odd equation")
                if j+m > d:
                    need(j+m in actual, "missing shift")
                else:
                    x,y = h.get(2*(j+m),(0,0))
                    need(x%4 == 2 and y%2 == 0, "true high row")
                count += 1
    return count


def shifts(q,d,j,l):
    powers = [1 << n for n in range(1,j.bit_length()-1)]
    return [j+s for s in powers if j+s>d and (s==2 or (j+s<2*q and (j+s)//2>l))]


def check_shifts():
    count = 0
    for j in (8,16,32):
        for q in range(j//2+1,j+1):
            for d in range(j,2*q):
                for l in (1,q-1):
                    ks = shifts(q,d,j,l)
                    want = []
                    for k in range(d+1,2*j):
                        s = k-j
                        if s not in (2,4,8,16,32):
                            continue
                        i = k//2
                        if i%2 or (i<q and i>l):
                            want.append(k)
                    need(ks == want, "usable even shifts")
                    if not ks:
                        continue
                    D = {i:(1,0) for i in (0,1,2,4,8,16,32) if i<=j}
                    B = {1:(1,0)}
                    if l>=2:
                        B[l-(l%2)] = (1,0)
                    C = add(D,B)
                    a = {i:z for i,z in scale(part(C,0),0,1).items() if i<q}
                    a[j] = (1,0)
                    ke = add(scale(a,-1),scale(part(C,0),0,1))
                    e = even_formula(D,B,ke,a)
                    for k in ks:
                        x,y = e.get(k,(0,0))
                        need(x%4==2 and y%2==0, "shift residual")
                        count += 1
    return count


def top(d,h):
    M = 3*h*(h-1)
    u = [1/h]
    for i in range(1,5):
        rhs = (1-2*d+i)*sum(u[k]*u[i-k] for k in range(1,i))
        rhs += -6*u[i-1] + 6*(i == 1) + 3*(i == 2)
        u.append(rhs*h/(2*(M-i)))
    return u


def check_top():
    for s in range(2,22):
        d = 6*s*s-1
        for h in (F(1+2*s),F(1-2*s)):
            u = top(d,h)
            for i in range(5):
                pp = sum(u[k]*u[i-k] for k in range(i+1))
                tp = u[i] + (u[i-1] if i else 0)
                tt = (1,2,1,0,0)[i]
                need((1-2*d+i)*pp - 6*tp + 3*tt == 0, "top exact rows")
            nu = v(u[2])
            need(v(u[3]) == nu and v(u[2]*u[4]/(u[3]*u[3])) < 0, "top inequality")


def bottom_ticks(D, n):
    # n>=2. p_n = 1 + D_n + Z_n mod 2,
    # Z=(1+x)Z^2+x D_even; residual arithmetic in F_2.
    z = [0]*(n+1)
    for i in range(1,n+1):
        src = bit(D.get(i-1, 0)) if i%2 else 0
        z[i] = z[i//2] ^ src
    return [(1 ^ bit(D.get(i,0)) ^ z[i]) if i>=2 else 0 for i in range(n+1)]


def quadratic_cone(n):
    return bin(n)[2:].startswith("11")


def check_bottom():
    count = 0
    for e in (F(2),F(-4),F(2,3)):
        for D in ({2:F(2),3:F(5,3)}, {2:F(3),3:F(1)}, {2:F(2),4:F(1)}, {2:F(3,5),4:F(1),5:F(1)}):
            n = 52
            B = dict(D)
            B[1] = F(1,2)
            h = series(B,n,e)
            pred = bottom_ticks(D,n)
            for i in range(2,n+1):
                need(bit(h[i]) == pred[i], "bottom recurrence")
                if set(D) <= {2,3} and i > 3:
                    want = 1 ^ (bit(D[2]) * int(quadratic_cone(i)))
                    need(bit(h[i]) == want, "quadratic resonance cone")
                count += 1
    return count


def run():
    check_defect()
    check_gap()
    check_one()
    count = check_half()
    check_top()
    return count, check_bottom(), check_shifts()


# Mutation aliases below are assembled in pieces so every source anchor is unique in the core.
CHANGES = (
    ("-6*(q+1)", "-6*(q-1)"), ("(4*q-1)", "(4*q+1)"),
    ("((d-3) % 4)", "((d-1) % 4)"), ("+ s < 2*q", "+ s < 2*q-2"),
    ("j % 4 == 1 else", "j % 4 == 3 else"), ("qbits = (1 << j)", "qbits = (2 << j)"),
    ("scale(part(B,0),-6)", "scale(part(B,0),-4)"), ("mul(ko,ko)),6)", "mul(ko,ko)),4)"),
    ("scale(de,-1)), 3)", "scale(de,1)), 3)"), ("j+i for i,(x,y) in po", "j+1+i for i,(x,y) in po"),
    ("return shifts ^ given", "return shifts | given"),
    ("(1-2*d+i)*sum", "(1-2*d-i)*sum"), ("2*(M-i)", "2*(M+i)"),
    ("j+s>d and", "j+s>=d and"), ("j+s<2*q and", "j+s<=2*q and"), ("(j+s)//2>l", "(j+s)//2>=l"),
    ("z[i//2] ^ src", "z[(i-1)//2] ^ src"), ("if i%2 else 0", "if not i%2 else 0"),
    ('startswith("11")', 'startswith("10")'), ("1 ^ bit(D.get(i,0))", "0 ^ bit(D.get(i,0))"),
    ("+ 6*bh - 3*bb", "+ 4*bh - 3*bb"), ("+ 3*source*(n == 1)", "+ 2*source*(n == 1)"),
)


def audit(src):
    b = src.encode("utf-8")
    need(not b.startswith(bytes((239,187,191))) and b"\r" not in b, "encoding")
    need(max(map(len,b.splitlines())) <= 240, "width")
    for a in ast.walk(ast.parse(src)):
        need(not isinstance(a, ast.Assert), "assert node")
        need(not (isinstance(a, ast.Constant) and isinstance(a.value, float)), "float literal")
        need(not (isinstance(a, ast.Attribute) and a.attr == "bit_count"), "version API")
        need(not (isinstance(a, ast.BinOp) and isinstance(a.op, ast.Pow)
                  and isinstance(a.right,ast.UnaryOp) and isinstance(a.right.op,ast.USub)), "negative power")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = Path(__file__).read_bytes().decode("utf-8")
    audit(src)
    result = run()
    core = src.split("# Mutation aliases")[0]
    for old,new in CHANGES:
        need(core.count(old) == 1, "mutation anchor " + old)
        ns = {}
        exec(compile(core.replace(old,new), "<mutant>", "exec"), ns)
        try:
            ns["run"]()
        except ArithmeticError:
            continue
        raise RuntimeError("uncaught mutation: " + old)
    print("jc2_q_ge_w_plus_2 exact slice regression")
    print("quadratic onset: q=2..16; deep endpoint: q=4..43; r=1 support: j=5..23 odd")
    print("ramified odd/even residual fixtures: %d; top branches: 40; rational bottom coefficients: %d; even shift rows: %d" % result)
    print("executed semantic source mutations rejected: %d/%d" % (len(CHANGES),len(CHANGES)))
    print("finite checks, not a solution of JC2")


if __name__ == "__main__":
    main()
