"""Exact independent tests of two congruences for the B2 Witten zeta function."""
import ast
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache
from itertools import accumulate
from math import comb, factorial
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(test, name):
    if not test:
        raise Mismatch(name)


def val(x, p):
    x = Q(x)
    if not x:
        return 10 ** 9
    a, b = abs(x.numerator), x.denominator
    z = 0
    while a % p == 0:
        a //= p
        z += 1
    while b % p == 0:
        b //= p
        z -= 1
    return z


def red(x, mod):
    x = Q(x)
    return x.numerator * pow(x.denominator, -1, mod) % mod


def bern(maximum):
    # Entringer triangles: the last entry in odd row d is tan^(d)(0).
    b = [Q(0)] * (maximum + 1)
    b[0], b[1] = Q(1), Q(-1, 2)
    row = [1]
    for d in range(1, maximum):
        row = [0] + list(accumulate(reversed(row)))
        if d % 2:
            k = d + 1
            sgn = (-1) ** (d // 2)
            b[k] = Q(sgn * k * row[-1], (2 ** k) * (2 ** k - 1))
    return b


@lru_cache(None)
def coeff(r):
    # Products of (1+x)^r and (1+2x)^r by integer convolutions.
    a = [comb(r, k) for k in range(r + 1)]
    b = [v << k for k, v in enumerate(a)]
    c = [0] * (2 * r + 1)
    for i, j in enumerate(a):
        for k, w in enumerate(b):
            c[i + k] += j * w
    return tuple(c)


def logterm(c, k, reverse=False):
    # log f and log g coefficients. log(2) multiplies polynomials below k.
    s = Q(0)
    for j, v in enumerate(c):
        t = k - j
        num = (-1) ** (t - 1) * (2 ** t + 1)
        den = t * (2 ** t if reverse else 1)
        s += Q(v * num, den)
    return s


def au(n, b):
    r = 2 * n - 1
    c = coeff(r)
    k = 3 * r + 1
    j = 4 * r + 2
    logs = logterm(c, k) + logterm(c[::-1], k, True)
    boundary = logs * b[j] * Q(1, 3 * j)
    pairs = sum(v * b[r+i+1] * b[3*r-i+1] * Q(1, (r+i+1)*(3*r-i+1)) for i, v in enumerate(c))
    return boundary + pairs, pairs, boundary


def scaled(n, b):
    x, p, f = au(n, b)
    factor = Q((2 ** (3*n+3)) * n * factorial(3*n), factorial(n) ** 2)
    u = x * Q(1, 3 ** (2*n-2))
    return u, x * factor, p * factor, f * factor


def alt(b, i):
    if i == 0:
        return Q(1, 2)
    return (2 ** (i+1) - 1) * b[i+1] * Q(1, i+1)


def cell(b, is_alt, a, step, d):
    # Alternating measure uses representatives 1,...,step; regular average uses 0,...,step-1.
    if is_alt:
        shift = a - step
        return (-1) ** (a-1) * sum(comb(d,i)*shift**(d-i)*step**i*alt(b,i) for i in range(d+1))
    return sum(comb(d,i)*a**(d-i)*step**i*b[i] for i in range(d+1))


def interpolated(n, b):
    # Direct integrals over rectangles, without the manuscript's moving denominators.
    r = 2*n-1
    c = coeff(r)
    high = 4*r+1
    avg = lru_cache(None)(lambda is_alt,a,m,d: cell(b,is_alt,a,m,d))
    # Polynomial primitive evaluated at (x,y)=(1,-1/2).
    center = sum(v * Q(-1, 2)**(r+k+1) * Q(1, r+k+1) for k,v in enumerate(c))
    total = Q(0)
    for a in (1, 2, 4, 5, 7, 8):
        for y in range(9):
            candidates = (0, -a % 9, (-5*a) % 9)
            root, = [rr for rr in candidates if (rr-y) % 3 == 0]
            if root == y:
                continue
            answer = sum(v * avg(True,a,9,3*r-k) * avg(False,y,9,r+k+1) * Q(1,r+k+1) for k,v in enumerate(c))
            if root == candidates[2]:
                answer -= center * avg(True,a,9,high)
            total += answer * Q(1, 9)
    for a in (1, 2):
        for y in (1, 2):
            for k,v in enumerate(c):
                total += v * 3**(3*r-k) * avg(True,a,3,3*r-k) * avg(False,y,3,r+k+1) * Q(1,3*(r+k+1))
    total *= Q(1, 3 ** (r-1))
    # Exceptional exponent: differentiate g^r in r, dividing by dj/dr=3.
    power = 3*r+1
    special = logterm(c[::-1], power, True)
    units = alt(b, high) * (1-3**high)
    total += 2 * 3 ** (power-1) * special * units
    return total * Q(-1, 1-2**(2*r+1))


def structural():
    for n in range(1, 100):
        r = 2*n-1
        i = 3*r+1
        need(i-1-val(factorial(i),3) >= r, "exceptional loss")
        for k in range(2*r+1):
            j = r+k+1
            need(j+k-1-val(factorial(k),3) >= r, "unit loss")
    for m in range(2, 400):
        for n in {max(1,m//2),m//2+1,max(1,(m+1)//4),(m+1)//4+1}:
            need((n>m//2) == (2*n-1>=m), "three threshold")
            need((n>(m+1)//4) == (4*n-2>=m), "two threshold")


def evaluate(fast):
    amax = 11 if fast else 90
    b = bern(8*(amax if fast else 266))
    need(b[:5] == [1,Q(-1,2),Q(1,6),0,Q(-1,30)], "Bernoulli base")
    expected = [Q(-11,4480), Q(-4581,1576960), Q(-287820799443,256502005760)]
    for n,x in enumerate(expected,1):
        need(au(n,b)[0] == x, "published value")
    need(au(1,b)[1] == Q(-1,480), "first convolution")
    u, w = {}, {}
    for n in range(1,amax+1):
        u[n], w[n], rem, bound = scaled(n,b)
        need(val(u[n],3) == val(w[n],2) == 0, "unit")
        need(val(rem,2) == 4*n-2, "binary exact error")
        odd = factorial(2*n) // (2**n * factorial(n))
        recon = -2*b[8*n-2] * odd * (1+2**(4*n-1)) * Q(1,4*n-1)
        need(recon == bound, "binary boundary rederived")
    for p, start, table in [(3,2,u),(2,3,w)]:
        counts = []
        for m in range(start,15):
            gap = p**(m-(2 if p==3 else 1))
            first = m//2+1 if p==3 else (m+1)//4+1
            pairs = list(range(first,amax-gap+1))
            if pairs:
                for n in pairs:
                    need(val(table[n+gap]-table[n],p) >= m, "period")
                counts.append((m,len(pairs)))
        if not fast:
            print("Period",p,counts)
    rows = [(2,10,1,9,[7]*9),(2,28,3,27,[25,25,16]*9),(3,11,9,81,[25,43,79,25,16,25,25,70,52])]
    for lo,hi,gap,mod,out in rows:
        for n in range(lo,min(hi,amax-gap)+1):
            need(red(u[n],mod) == red(u[n+gap],mod) == out[n-lo], "anchors")
    h = [interpolated(n,b) for n in range(1,4 if fast else 10)]
    need(h[:2] == [Q(12877,280),Q(51009697615363,98560)], "integral regressions")
    errors = [val(u[n]-x,3) for n,x in enumerate(h,1)]
    need(all(v>=2*n-1 for n,v in enumerate(errors,1)), "ternary integral")
    mahler = []
    tail = h[:]
    while tail:
        mahler.append(red(tail[0],729))
        tail = [y-x for x,y in zip(tail,tail[1:])]
    need(mahler[:3] == GOLD_MAHLER[:3], "three integral moments")
    if not fast:
        need(mahler == GOLD_MAHLER, "Newton coefficients")
        need(errors == GOLD_ERRORS, "ternary error depths")
        # Taylor of H(n+t) through t^2 from U at n,n+9,n+18; r>=8.
        jets = []
        for n in range(5,14):
            a,bb,c = u[n],u[n+9],u[n+18]
            d1 = red((bb-a)*Q(1,9),9)
            d2 = red((c-2*bb+a)*Q(1,162),9)
            jets.append((d1,d2))
        need(all(j[0]==0 for j in jets), "derivative in every class")
        print("Taylor (linear,quadratic) mod 9 at 5..13:",jets)
        print("Newton coefficients at 1 modulo 729:",mahler)
        print("Exact v3 differences at 1..9:",errors)
        print("Exact units, convolution, and boundary:",amax)
        for prime, orders, base in [(3,(7,),2),(2,(8,9),1)]:
            for order in orders:
                g = prime**(order-base)
                low = order//2+1 if prime == 3 else (order+1)//4+1
                for n in range(low,low+4):
                    x,y,rem,_ = scaled(n+g,b)
                    ch = x-u[n] if prime == 3 else y-w[n]
                    need(val(ch,prime) >= order, "distant edge")
                    need(val(rem,2) == 4*(n+g)-2, "distant binary error")
                print("Sparse edge",prime,order,"from",low,"through",low+3,"gap",g)
    structural()


GOLD_MAHLER = [637, 630, 639, 216, 81, 243, 0, 0, 0]
GOLD_ERRORS = [1, 3, 5, 7, 9, 11, 13, 15, 17]


# MUTATIONS
CHANGES = [
    ("sgn = (-1) ** (d // 2)", "sgn = (-1) ** (d // 2 + 1)"),
    ("(2 ** k - 1))", "(2 ** k + 1))"),
    ("b[0], b[1] = Q(1), Q(-1, 2)", "b[0], b[1] = Q(1), Q(1, 2)"),
    ("comb(r, k) for k", "comb(r+1, k) for k"),
    ("v << k for k", "v << (k+1) for k"),
    ("num = (-1) ** (t - 1)", "num = (-1) ** t"),
    ("(2 ** t + 1)", "(2 ** t - 1)"),
    ("t * (2 ** t if reverse else 1)", "t * (2 ** (t+1) if reverse else 1)"),
    ("k = 3 * r + 1", "k = 3 * r + 2"),
    ("j = 4 * r + 2", "j = 4 * r + 1"),
    ("logterm(c[::-1], k, True)", "logterm(c, k, True)"),
    ("Q(1, 3 * j)", "Q(1, 2 * j)"),
    ("(r+i+1)*(3*r-i+1)", "(r+i+2)*(3*r-i+1)"),
    ("boundary + pairs, pairs", "boundary - pairs, pairs"),
    ("(2 ** (3*n+3))", "(2 ** (3*n+2))"),
    ("Q(1, 3 ** (2*n-2))", "Q(1, 3 ** (2*n-1))"),
    ("return Q(1, 2)", "return Q(1, 3)"),
    ("(2 ** (i+1) - 1)", "(2 ** (i+1) + 1)"),
    ("shift = a - step", "shift = a + step"),
    ("(-1) ** (a-1)", "(-1) ** a"),
    ("a**(d-i)*step**i*b[i]", "a**(d-i)*step**i*b[d-i]"),
    ("high = 4*r+1", "high = 4*r+2"),
    ("v * Q(-1, 2)**", "v * Q(1, 2)**"),
    ("for a in (1, 2, 4, 5, 7, 8)", "for a in (1, 2, 4, 5, 7)"),
    ("if root == y:", "if root != y:"),
    ("answer * Q(1, 9)", "answer * Q(1, 3)"),
    ("v * 3**(3*r-k)", "v * 3**(3*r-k+1)"),
    ("Q(1,3*(r+k+1))", "Q(1,9*(r+k+1))"),
    ("total *= Q(1, 3 ** (r-1))", "total *= Q(1, 3 ** r)"),
    ("special = logterm(c[::-1], power, True)", "special = logterm(c, power, True)"),
    ("(1-3**high)", "(1+3**high)"),
    ("2 * 3 ** (power-1)", "2 * 3 ** power"),
    ("Q(-1, 1-2**(2*r+1))", "Q(1, 1-2**(2*r+1))"),
    ("(1+2**(4*n-1))", "(1+2**(4*n+1))"),
]

def validate_source(data):
    need(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "source encoding")
    need(not data.startswith(b"#!") and max(map(len,data.splitlines())) <= 115, "source shape")
    tree = ast.parse(data)
    need(not any(type(x).__name__ in ("Div","Assert") for x in ast.walk(tree)), "syntax restrictions")
    numeric = [x.value for x in ast.walk(tree) if isinstance(x,ast.Constant)]
    need(all(isinstance(x,(int,str,bytes,bool,type(None))) for x in numeric), "numeric syntax")


def mutate():
    data = Path(__file__).read_bytes()
    validate_source(data)
    body, rest = data.decode("ascii").split("\n# MUTATIONS\n", 1)
    with tempfile.TemporaryDirectory() as td:
        path = Path(td,"variant.py")
        for no,(old,new) in enumerate(CHANGES,1):
            need(body.count(old) == 1 and old != new, "edit selector "+str(no))
            changed = body.replace(old,new)
            need(sum(x!=y for x,y in zip(changed.splitlines(),body.splitlines())) == 1, "physical edit")
            path.write_bytes((changed+"\n# MUTATIONS\n"+rest).encode("ascii"))
            opts = (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
            if sys.flags.optimize:
                opts.append("-"+"O"*sys.flags.optimize)
            done = subprocess.run([sys.executable,*opts,str(path),"--probe"],capture_output=True)
            need(done.returncode == 63 and not done.stderr and done.stdout.startswith(b"FAIL "), "mutant "+str(no))
    need(len(CHANGES) >= 24, "mutation coverage")


if __name__ == "__main__":
    try:
        arg = sys.argv[1:]
        if arg == ["--mutate"]:
            mutate()
            evaluate(False)
        elif arg == ["--probe"]:
            evaluate(True)
        elif not arg:
            validate_source(Path(__file__).read_bytes())
            evaluate(False)
        else:
            raise Mismatch("unrecognized mode")
    except Mismatch as error:
        print("FAIL",error)
        sys.exit(63)
