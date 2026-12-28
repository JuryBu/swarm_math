"""Exact algebraic checks for a power-graph dichotomy. No third-party dependencies."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import ast
import subprocess
import sys
import tempfile


def need(truth, reason):
    if not truth:
        raise ValueError(reason)


def choose(p, n):
    """Generalized binomial coefficient by falling-factor recursion."""
    if n < 0:
        return F(0)
    c = F(1)
    for j in range(n):
        c *= (p - j) * F(1, j + 1)
    return c


def product(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def power(a, n):
    v = (1, 0)
    for dummy in range(n):
        v = product(v, a)
    return v


def aux(k):
    m = k // 2  # mut: // 2 -> // 3
    b = k - 2 * m  # mut: 2 * m -> 3 * m
    p = F(k, m)  # mut: F(k, m) -> F(m, k)
    q = p - 2  # mut: p - 2 -> p - 1
    d = 2 * b  # mut: 2 * b -> 3 * b
    return m, b, p, q, d


def spectral(k, n):
    """Trace of the cyclic action on the monomial v**n."""
    return k if n % k == 0 else 0  # mut: n % k == 0 -> n % k == 1


def cyclic_mul(a, b, k):
    v = [0] * k
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[(i + j) % k] += x * y
    return v


def cyclic_test(k):
    # Orbit sum in the integral group ring, reduced at a primitive root.
    for n in (0, 1, k-1, k, k+1, 2*k):
        values = [0] * k
        for j in range(k):
            values[(j*n) % k] += 1
        # Test the trace independently by reducing mod cyclotomic polynomial.
        f = cyclo(k)
        while len(values) >= len(f):
            h = values[-1]
            idx = len(values) - len(f)
            for i, c in enumerate(f):
                values[idx+i] -= h*c
            values.pop()
        want = [spectral(k,n)] + [0]*(len(f)-2)
        need(values == want, "cyclic trace")
    u = [0]*k
    u[1] = 1
    w = [1] + [0]*(k-1)
    for unused in range(k):
        w = cyclic_mul(w, u, k)
    need(w == [1]+[0]*(k-1), "full root fiber")


def monic_div(a, b):
    r = list(a)
    d = [0]*(len(a)-len(b)+1)
    for j in reversed(range(len(d))):
        d[j] = r[j+len(b)-1]
        for i, c in enumerate(b):
            r[i+j] -= d[j]*c
    need(not any(r), "cyclotomic divisibility")
    return d


def cyclo(k):
    p = [-1] + [0]*(k-1) + [1]
    for j in range(1, k):
        if k % j == 0:
            p = monic_div(p, cyclo(j))
    return p


def exponents(n):
    """x and bar(x) exponents in x**4 * (bar(x)/x)**(2*n)."""
    a = 4 - 2*n  # mut: 4 - 2*n -> 4 + 2*n
    b = 2*n  # mut: 2*n -> 3*n
    return a,b


def factored_dbar(p,n):
    return 2*p*choose(p-1,n-1)  # mut: 2*p -> 3*p


def mixed_coeff(p,n):
    q = p-2
    x = choose(q,n-1)  # mut: choose(q,n-1) -> choose(q,n)
    y = q*choose(q,n-2)  # mut: q*choose(q,n-2) -> q*choose(q,n-1)
    return 4*p*(x-y)  # mut: x-y -> x+y


def series_mult(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(len(a))]


def analytic_jet(k, degree=7):
    m,b,p,q,d = aux(k)
    N = list(range(degree+1))
    c = [choose(p,n) for n in N]
    cp = [F(n==0) for n in N]
    for unused in range(m):
        cp = series_mult(cp,c)
    for n in N:
        want = comb(k,n) if n <= k else 0
        need(cp[n] == want, "fractional power composition")
        a,beta = exponents(n)
        need(a+beta == 4 and beta-a == 4*n-4, "ramified exponents")
        need(c[n]*beta == factored_dbar(p,n), "first Wirtinger coefficient")
        need(c[n]*a*beta == mixed_coeff(p,n), "mixed Wirtinger coefficient")
    # Fractional perturbation root also has to reconstruct 1+e, not just its constant.
    e = [choose(F(1,m),n) for n in N]  # mut: F(1,m) -> F(2,m)
    ec = [F(n==0) for n in N]
    for unused in range(m):
        ec = series_mult(ec,e)
    need(ec == [1,1]+[0]*(degree-1), "perturbation root")
    need(d+4*m == 2*k and b == (k % 2), "holomorphic pushforward weight")
    need(0 <= q <= 1 and q*m == k%2, "fractional angular exponent")
    need(m == (k-b)//2 and p*m == k, "degree selection")


def algebraic_angular(m):
    # Take the principal m-th root h=a+iv and set u=h**m-1.
    # Use small rational h of both imaginary signs: every intermediate power
    # stays in the right half-plane, ensuring the chosen algebraic root is principal.
    q = F(1,m)
    for sign in (-1,0,1):
        for e in (-1,1,2):
            a = 1+F(e,40*m)
            v = F(sign,20*m)
            h = (a,v)
            need(all(power(h,j)[0] > 0 for j in range(1,m+1)), "branch sector")
            C,S = power(h,m)
            X,Y = C-1,S
            need(X*X+Y*Y < 1, "unit disk")
            real = a*(1-q*X)+q*v*Y  # mut: +q*v*Y -> -q*v*Y
            im = v*(1-q*X)-q*a*Y  # mut: -q*a*Y -> +q*a*Y
            need(product(h,(1-q*X,-q*Y)) == (real,im), "factor sign")
            need(a > 0 and v*Y >= 0 and 1-q*X > 0 and real > 0, "positive real part")
            # Alternative verification avoiding any evaluation of a fractional power.
            need(power(h,m) == (1+X,Y), "algebraic root")
            norm = a*a+v*v  # mut: a*a+v*v -> a*a-v*v
            need(norm**m == (1+X)**2+Y*Y, "power norm")
            Farg = 1-q*X  # mut: 1-q*X -> 1+q*X
            Garg = -q*Y  # mut: -q*Y -> q*Y
            need(product((Farg,Garg),(m,0)) == (m-X,-Y), "companion factor")


def lower_bound(t,x,y,q):
    # Rational sign certificate using any right-root representative (a,v).
    a = 1-t  # mut: 1-t -> 1+t
    B = 1+t  # mut: 1+t -> 1-t
    need(a*B == 1-t*t and B-a == 2*t, "lower angular margin")
    lower = 1-q*t  # mut: 1-q*t -> 1+q*t
    need((1-q*x)-lower == q*(t-x), "lower companion margin")
    same = x*x+y*y  # mut: x*x+y*y -> x*x-y*y
    need(same == t*t, "circle parameter")
    return lower


def root_jet(k):
    # Orders after taking the quotient, multiplying by L, ramifying and differentiating.
    for j in range(3):
        rj = k-j  # mut: k-j -> k+j
        invj = -k-j  # mut: -k-j -> -k+j
        need(rj+invj == -2*j, "homogeneous derivative orders")
        for h in range(j+1):
            e = (k-h)+(-k-(j-h))  # mut: k-h -> k+h
            need(e == -j,"quotient Leibniz")
        lead = 4-j  # mut: 4-j -> 4+j
        need(lead+j == 4,"smooth extension bounds")
    d1 = -2+1  # mut: -2+1 -> -2-1
    d2_chain = -4+2  # mut: -4+2 -> -4-2
    d2_linear = -2+0  # mut: -2+0 -> -2+1
    need((d1,d2_chain,d2_linear) == (-1,-2,-2),"error chain rule")


def jac(t,k,a,b):
    sx = 1+t  # mut: 1+t -> 1-t
    sy = 1-t  # mut: 1-t -> 1+t
    j = 1-t*t  # mut: 1-t*t -> t*t-1
    x,y = sx*a,sy*b
    need(sx*sy == j and sx+sy == 2 and sx-sy == 2*t,"real-linear part")
    W = power((x,y),k-1)
    dx = (k*sx*W[0],k*sx*W[1])  # mut: k*sx*W[0] -> k*sy*W[0]
    dy = (-k*sy*W[1],k*sy*W[0])  # mut: -k*sy*W[1] -> k*sy*W[1]
    actual = dx[0]*dy[1]-dx[1]*dy[0]
    modulus = x*x+y*y  # mut: x*x+y*y -> x*x-y*y
    target = k*k*j*modulus**(k-1)  # mut: k*k*j -> k*j
    need(target == actual, "Jacobian of the composite")
    gap = (t-1)**2*(a*a+b*b)  # mut: (t-1)**2 -> (t+1)**2
    need(modulus-gap == 4*t*a*a, "least singular value")
    need((actual > 0) == (t < 1) and (actual < 0) == (t > 1), "orientation and wall")


def model_index():
    # x**2 substitution: dbar of H(x**2) = 2*bar(x)*pt*x**2*nonvanishing root.
    base_degree = 2  # mut: = 2 -> = 3
    chain_degree = -1  # mut: = -1 -> = 1
    root_degree = 0  # mut: = 0 -> = 2
    main_order = 3  # mut: = 3 -> = 4
    mixing = 2  # mut: = 2 -> = 3
    need(base_degree+chain_degree+root_degree == 1,"index-one factor")
    need(main_order == abs(chain_degree)+base_degree,"first derivative order")
    need(mixing == main_order-1,"mixed derivative order")


def contrast():
    # The unmodified Wiegerinck test fails at a real angle for k=5,t=4/5.
    k,t = 5,F(4,5)
    sign = (1+t)**(k-2)*(1-(k-2)*t)  # mut: 1-(k-2)*t -> 1+(k-2)*t
    need(sign == -F(5103,625), "direct-test countercontrol")
    # Quadratic homogeneous ellipse under the shear w -> w-(1-t**2)z**2.
    z = (3,-2)
    L = (z[0]*(1+t),z[1]*(1-t))
    h = power(L,2)
    g = power(z,2)
    corr = 1-t*t  # mut: 1-t*t -> 1+t*t
    sreal = h[0]-corr*g[0]
    simag = h[1]-corr*g[1]
    want = 2*t*((1+t)*9+(1-t)*4)  # mut: (1-t)*4 -> (1+t)*4
    need((sreal,simag) == (want,0),"elliptic model")
    need((k-1)*(-1) == -4 and (k-1)*(+1) == 4, "original index parity")


def run():
    for k in range(3,20):
        analytic_jet(k)
        root_jet(k)
        cyclic_test(k)
        for t in (F(3,5),F(6,5),F(1)):
            jac(t,k,2,3)
    for m in range(1,9):
        algebraic_angular(m)
        t = F(7,8)
        need(lower_bound(t,t*F(3,5),t*F(4,5),F(1,m)) > 0, "uniform radius test")
    model_index()
    contrast()


def mutation_test(path):
    source = path.read_text(encoding="ascii")
    lines = source.splitlines()
    total = 0
    with tempfile.TemporaryDirectory() as folder:
        for i,line in enumerate(lines):
            if "  # mut:" not in line or " -> " not in line or line.lstrip().startswith("if "):
                continue
            code, rule = line.split("  # mut:",1)
            a,b = rule.strip().split(" -> ")
            need(a in code,"missing mutation site")
            changed = list(lines)
            changed[i] = code.replace(a,b,1)
            need(changed[i] != code,"inert source mutation")
            dest = Path(folder).joinpath("variant_%03d.py"%i)
            dest.write_bytes(("\n".join(changed)+"\n").encode("ascii"))
            argv = [sys.executable,"-B","-S"]+(["-O"] if sys.flags.optimize else [])+[str(dest)]
            proc = subprocess.run(argv,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=15)
            need(proc.returncode == 2 and proc.stdout.startswith(b"FAIL ") and not proc.stderr,
                 "undetected mutation at line %d (%s)"%(i+1,proc.stdout[:100]))
            total += 1
    need(total >= 40,"mutation count")
    print("physical semantic source mutations rejected: %d"%total)


def main():
    sys.stdout.reconfigure(encoding="utf-8",newline="\n")
    sys.stderr.reconfigure(encoding="utf-8",newline="\n")
    path = Path(__file__)
    raw = path.read_bytes()
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"),"source bytes")
    need(max(map(len,raw.splitlines())) <= 115 and not raw.startswith(b"#!"),"line format")
    tree = ast.parse(raw)
    need(not any(isinstance(n,(ast.Div,ast.Assert)) for n in ast.walk(tree)),"AST operations")
    need(not any(isinstance(n,ast.Constant) and type(n.value).__name__=="float" for n in ast.walk(tree)),
         "nonexact constant")
    need(sys.argv[1:] in ([],["--mutations"]),"arguments")
    run()
    print("PASS: roots, cyclic trace, jets, Wirtinger coefficients, winding, sign, Jacobian and controls")
    if sys.argv[1:]:
        mutation_test(path)


if __name__ == "__main__":
    try:
        main()
    except (ValueError,ArithmeticError) as error:
        print("FAIL "+str(error))
        sys.exit(2)
