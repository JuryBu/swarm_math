"""Exact witnesses for free Bernoulli sums. Run optionally with --mutations."""
import ast
import hashlib
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def need(ok, name):
    if not ok:
        raise Rejected(name)


def cat(j):
    return math.comb(2 * j, j) // (j + 1)  # m01


def bern(k, p):
    # Coefficient of w^(k-1) in p(1-w)^(-1) C(pw(1-w)^(-2)).
    d = k - 1  # m02
    return sum((-1) ** j * cat(j) * p ** (j + 1) * math.comb(d + j, d - j) for j in range(d + 1))  # m03


def mul(a, b, t):
    return [sum(a[i] * b[j-i] for i in range(j+1) if i < len(a) and j-i < len(b)) for j in range(t+1)]


def moments(ks):
    # Noncrossing recursion by the block containing 1 and its gaps.
    out = [Q(1)]
    for t in range(1, len(ks) + 1):
        power = [Q(1)]
        ans = 0
        for j in range(1, t+1):
            power = mul(power, out, t-j)  # m04
            ans += ks[j-1] * power[t-j]  # m05
        out.append(ans)
    return out


def nar(k, l):
    return sum(Q(math.comb(k, j) * math.comb(k, j-1), k) * l ** j for j in range(1, k+1))  # m06


def check_sums():
    need([cat(j) for j in range(6)] == [1, 1, 2, 5, 14, 42], "Catalan")
    for n, p in [(2, Q(1, 17)), (3, Q(1, 3)), (5, Q(4, 5)), (7, Q(6, 7)), (8, Q(5, 8))]:
        l = n * p  # m07
        ks = [bern(j, p) for j in range(1, 11)]
        need(moments(ks)[1:] == [p] * 10, "Bernoulli moments")
        need(ks[1] == p * (1-p), "second cumulant")
        need(ks[2] == p * (1-p) * (1-2*p), "third cumulant")  # m08
        a = moments([n*k for k in ks])  # m09
        b = moments([l] * 10)
        ns = [nar(k, l) for k in range(1, 11)]
        need(b[1:] == ns, "Narayana")
        aa = mul(a, a, 10)
        for j in range(1, 11):
            val = aa[j] - n * aa[j-1]  # m10
            val += (n-2)*a[j]  # m11
            val += (n-n*n*p)*a[j-1]  # m12
            need(val == 0, "binomial Stieltjes polynomial")
        need(b[2]-a[2] == n*p*p, "variance difference")  # m13
        mid = 1 + (n-2)*p  # m14
        rad2 = 4*(n-1)*p*(1-p)  # m15
        for z in [-2, 0, 1, 2, n, 2*n]:
            lin = (n-2)*z + n - n*n*p  # m16
            disc = lin*lin + 4*(n-1)*z*(z-n)  # m17
            need(disc == n*n*((z-mid)**2-rad2), "edge discriminant")
        need(mid*mid-rad2 == (1-l)**2, "lower atom residue")  # m18
        need((n-mid)**2-rad2 == (n-1-l)**2, "upper atom residue")  # m19
        p0 = max(0, 1-l)
        pn = max(0, 1-n*(1-p))
        need(p0 + pn <= 1 and p0*pn == 0, "extreme atoms")
    ps = [Q(1, 3), Q(1, 7), Q(1, 23), Q(2, 11)]
    l = sum(ps)
    s = sum(p*p for p in ps)
    v = moments([sum(bern(j, p) for p in ps) for j in range(1, 7)])
    need(v[1] == l and v[2] == l*l+l-s, "unequal moments")
    need(v[3] == l**3 + 3*l*(l-s) + l-3*s+2*sum(p**3 for p in ps), "unequal third")  # m20


def amin(u, v):
    if u <= 0 <= v:
        return 0
    return min(abs(u), abs(v))  # m21


def atan_bounds(d, n):
    x = Q(1, d)
    a = sum((-1)**j * x**(2*j+1) * Q(1, 2*j+1) for j in range(n))  # m22
    b = a + (-1)**n*x**(2*n+1)*Q(1, 2*n+1)  # m23
    return min(a,b), max(a,b)


def pi_bounds():
    a,b = atan_bounds(5, 9)
    c,d = atan_bounds(239, 4)
    return 16*a-4*d, 16*b-4*c  # m24


def ratio(j, m, d):
    return Q(d*(m+2*j*d), m*(d*d+1)+2*j*d)  # m25


def sqrt_bounds(j, m):
    k = 65536
    i = math.isqrt((m*m-j*j)*k*k)  # m26
    return Q(i, m*k), Q(i+1, m*k)  # m27


def integral(d, m):
    # Enclose the normalized cost W / p^(3/2) for p=d^(-2).
    total_lo = 0
    total_hi = 0
    k = 1 << 20
    for j in range(-m, m):
        u,v = ratio(j,m,d), ratio(j+1,m,d)
        need(v > u, "rational integrand monotonicity")
        sl,sh = sqrt_bounds(j,m)
        tl,th = sqrt_bounds(j+1,m)
        lo = amin(u,v)*min(sl,tl)  # m28
        hi = max(abs(u),abs(v))*max(sh,th)  # m29
        total_lo += (k*lo).__floor__()
        total_hi += (k*hi).__ceil__()
    pl,ph = pi_bounds()
    return Q(2*total_lo, k*m)*ph**-1, Q(2*total_hi, k*m)*pl**-1  # m30


def quadrature():
    pl,ph = pi_bounds()
    need(Q(3141592653589,10**12) < pl < ph < Q(3141592653590,10**12), "Machin")
    a,b = atan_bounds(5, 3)
    need(a < Q(197396,10**6) < b, "atan remainder")
    need(amin(-2,-1) == 1 and amin(-1,2) == 0, "absolute-value envelope")
    need(ratio(0,11,4) == Q(4,17) and ratio(11,11,4) == Q(36,25), "ratio anchor")
    a,b = sqrt_bounds(1,2)
    need(4*a*a <= 3 <= 4*b*b and b-a == Q(1,131072), "radical")
    pairs = []
    for d in [4,64,1024]:
        a,b = integral(d, 320)
        # Independent conservative analytic comparison and exact grid-regression witnesses.
        need(a < b and b-a < Q(1,40), "integral tightness")
        need(a < Q(8,3)*pl**-1 + Q(10,d) and b > Q(8,3)*ph**-1 - Q(10,d), "leading bound")
        pairs.append(((100000*a).__floor__(), (100000*b).__ceil__()))
    return pairs


def rational_tests():
    # Exact cancellation of derivative of R in the v-coordinate. Choose rational square root.
    for v in [Q(1,4), Q(1,2), Q(5,7)]:
        t = Q(1,2)
        for h in [Q(17,16), Q(33,32)]:
            y = (h*h-1)*Q(1,4)  # m31
            p = y*(t*v*(1+v))**-1
            c = 2*(1+h)**-1  # m32
            cp = -4*((1+h)**2*h)**-1  # m33
            need(c+y*c*c == 1, "Catalan identity")
            need(cp*(1+2*y*c)+c*c == 0, "Catalan derivative")  # m34
            w = v*(1+v)**-1
            R = (1+v)*t*p*c  # m35
            need(w*R*R+(1-w)*R-t*p == 0, "Bernoulli inverse")
            dkt = (1+v)*p*cp*p*v*(1+v)  # m36
            dw = (1+v)**-2  # m37
            need(dkt*dw == p*p*v*cp, "log primitive")
    b = Q(33,1024)
    err = (1-4*b)**-2-1  # m38
    need(Q(31,100) < err < Q(1,2), "analytic majorant")
    r = Q(1,32)
    need(r*(1+r) == b and 4*r*r == Q(1,256), "outer ray")  # m39
    e = Q(257,256)**2
    geom = e*Q(1,4) + (e-1)*Q(1,2)  # m40
    need(Q(1,4)<geom<Q(3,10), "argument-sector loss")
    need(3*9216 < 30000 and 32**2*9 == 9216, "irregular constants")
    # Split absolute cosine integral: on [0,pi/2], s=sin(theta), integrate 2*s^2.
    half = 2*Q(1,3)  # m41
    need(2*half==Q(4,3) and 4*half==Q(8,3), "first-order integral")
    for p in [Q(1,9), Q(2,5), Q(5,6)]:
        A = 1+p
        B2 = 4*p
        for y in [Q(-1,7), Q(0), Q(1,2)]:
            # y=B cos(theta), multiply the partial fraction by B^2.
            rhs = (-y+A)*(A+y)-(A*A-B2)  # m42
            need(rhs == B2-y*y and A*A-B2==(1-p)**2, "one-trial primitive")


def tests():
    check_sums()
    rational_tests()
    w = quadrature()
    need(w == EXPECT, "certified quadrature grid")
    print("NC/series 10 orders; five binomial arrays, one unequal array; inverse/primitive: PASS")
    print("one-trial normalized 1e-5 enclosures, h=1/4,1/64,1/1024:", w)
    print("analytic witnesses: PASS (finite checks do not prove the uniform theorem)")


EXPECT = [(84069,85404), (84245,85495), (84245,85496)]

# Distinct tagged source sites. Only a single indicated occurrence is changed in each child file.
EDITS = [
    ("2 * j", "3 * j"), ("k - 1", "k"), ("(-1) ** j", "(1) ** j"),
    ("power, out,", "power, [1],"), ("ks[j-1]", "ks[0]"), ("l ** j", "l ** (j+1)"),
    ("n * p", "(n+1) * p"), ("1-2*p", "1-3*p"), ("[n*k", "[(n+1)*k"),
    ("- n *", "+ n *"), ("(n-2)", "(n-1)"), ("n-n*n*p", "n+n*n*p"),
    ("n*p*p", "n*n*p*p"), ("(n-2)", "(n-3)"), ("4*(n-1)", "3*(n-1)"),
    ("n*n*p", "n*p"), ("4*(n-1)", "3*(n-1)"), ("(1-l)**2", "(2-l)**2"),
    ("(n-1-l)", "(n+1-l)"), ("3*l*(l-s)", "2*l*(l-s)"),
    ("min(abs", "max(abs"), ("(-1)**j", "(1)**j"), ("(-1)**n", "0**n"),
    ("16*a", "15*a"), ("m+2*j*d", "m+3*j*d"), ("m*m-j*j", "m*m+j*j"),
    ("Q(i+1,", "Q(i+2,"), ("min(sl,tl)", "max(sl,tl)"), ("max(sh,th)", "min(sh,th)"),
    ("2*total_lo", "3*total_lo"), ("h*h-1", "h*h+1"), ("2*(1+h)", "3*(1+h)"),
    ("-4*", "-3*"), ("1+2*y*c", "1+3*y*c"), ("(1+v)*t", "(1-v)*t"),
    ("p*cp*p", "p*cp*2*p"), ("**-2", "**-1"), ("1-4*b", "1-2*b"),
    ("4*r*r", "3*r*r"), ("e*Q(1,4)", "e*Q(1,3)"), ("2*Q(1,3)", "2*Q(1,4)"),
    ("(-y+A)", "(y+A)")
]


def check_source(p):
    b = p.read_bytes()
    need(b.isascii() and b.endswith(b"\n") and b"\r" not in b and not b.startswith(b"#!"), "source")
    need(max(map(len, b.splitlines())) <= 115, "width")
    for x in ast.walk(ast.parse(b)):
        need(not isinstance(x, (ast.Div, ast.Assert)), "syntax")
        if isinstance(x, ast.Constant):
            need(type(x.value).__name__ != "float", "numeric literal")
    return b.decode("ascii")


def mutations(src):
    with tempfile.TemporaryDirectory() as tmp:
        for i,(a,b) in enumerate(EDITS,1):
            lines = src.splitlines(keepends=True)
            tag = "# m%02d" % i
            targets = [j for j,line in enumerate(lines) if line.rstrip().endswith(tag)]
            need(len(targets)==1 and lines[targets[0]].count(a)==1, "edit specification %d" % i)
            ix = targets[0]
            lines[ix] = lines[ix].replace(a,b,1)
            child = pathlib.Path(tmp).joinpath("variant_%02d.py" % i)
            child.write_bytes("".join(lines).encode("ascii"))
            receipts = []
            for mode in [[],["-O"]]:
                cmd = [sys.executable,"-B","-S"]+mode+[str(child)]
                p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                need(p.returncode==2 and p.stderr==b"" and p.stdout.startswith(b"REJECT "), "mutant %d" % i)
                receipts.append(p.stdout)
            need(receipts[0]==receipts[1], "dual rejection")
            print("m%02d" % i, hashlib.sha256(child.read_bytes()).hexdigest()[:16],
                  receipts[0].decode("ascii").strip(), "rc=2 stderr=0 both")


def main():
    src = check_source(pathlib.Path(__file__))
    tests()
    if sys.argv[1:] == ["--mutations"]:
        mutations(src)
    else:
        need(not sys.argv[1:], "arguments")


if __name__ == "__main__":
    try:
        main()
    except Rejected as e:
        print("REJECT", str(e))
        sys.exit(2)
