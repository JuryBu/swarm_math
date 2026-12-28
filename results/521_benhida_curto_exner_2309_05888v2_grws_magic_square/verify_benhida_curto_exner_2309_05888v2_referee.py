"""Independent exact checks for the 159-line anonymous GRWS manuscript; Python 3.9+."""
import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", errors="strict", newline="\n")

Z, U = Q(0), Q(1)
K = 12


class Reject(Exception):
    pass


def need(ok, name):
    if not ok:
        raise Reject(name)


def div(a, b):
    return Q(a, b)


def wt(N, D, q, n):
    return div(1 + N * q**n, 1 + D * q**n)  # @weight


def moments(N, D, q, upto):
    g = [U]
    for n in range(upto):
        g.append(g[-1] * wt(N, D, q, n))  # @gamma
    return g


def det(H):
    n = len(H)
    ans = Z
    for perm in itertools.permutations(range(n)):
        inversions = sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        ans += (-1)**inversions * math.prod(H[i][j] for i, j in enumerate(perm))  # @det
    return ans


def hank(g, n, k):
    return det([[g[n+i+j] for j in range(k)] for i in range(k)])  # @hank


def closed3(N, D, p, n):
    x = p**n
    a = p**2 * x**3 * (p-1)**2 * (p**2-1) * (D-N)**2  # @h3a
    b = (D-p*N) * (N+x)**2 * (N+p*x)  # @h3b
    c = (D+x)**3 * (D+p*x)**3 * (D+p**2*x)**2 * (D+p**3*x)  # @h3c
    return div(a*b, c)


def mult(a, b, k):
    return [sum((a[i] * b[n-i] for i in range(n+1)), Z) for n in range(k+1)]


def ppow(base, e, k):
    y = [U] + [Z]*k
    for unused in range(e):
        y = mult(y, base, k)
    return y


def deficits(N, D, theta, k):
    # ODE: (1+Nt)(1+Dt)H' = theta*(N-D)*H; H(0)=1.
    a = [U]
    for j in range(k):
        prev = a[j-1] if j else Z
        b = (theta*(N-D) - j*(N+D))*a[j]  # @ode1
        c = (j-1)*N*D*prev  # @ode2
        a.append(div(b-c, j+1))  # @ode3
    return [Z] + [-v for v in a[1:]]


def log_deriv_oracle(N, D, theta, k):
    # exp(sum S_j*t^j/j); recover -H' then integrate.
    S = [(1-theta)*(-N)**j + (1+theta)*(-D)**j for j in range(k)]  # @logder
    v = [U]
    for r in range(1, k):
        v.append(div(sum(S[j]*v[r-j] for j in range(1, r+1)), r))
    return [Z] + [div(theta*(D-N)*v[m-1], m) for m in range(1, k+1)]  # @int


def pole2(N, D, t):
    return -div(t*(D-N)*((1-t)*N+(1+t)*D), 2)  # @d2


def f_ok(N, D, theta):
    return N == D or (N < D and (1-theta)*N + (1+theta)*D <= 0)  # @bf


def taylor_case(N, D, q, theta, yes):
    d = deficits(N, D, theta, K)
    need(d[1] == theta*(D-N) and d[2] == pole2(N, D, theta), "derivatives")
    need(d == log_deriv_oracle(N, D, theta, K), "exp-log-ODE")
    a = [U] + [-v for v in d[1:]]
    A, B = theta.numerator, theta.denominator
    # H^B * (1+Dt)^A = (1+Nt)^A in Q[t] modulo t^(K+1).
    den = [U, D] + [Z]*(K-1)
    num = [U, N] + [Z]*(K-1)
    need(mult(ppow(a, B, K), ppow(den, A, K), K) == ppow(num, A, K), "algebraic-root")
    need(f_ok(N, D, theta) == yes and (min(d) >= 0) == yes, "threshold")
    if N < D and theta < 1 and (1-theta)*N+(1+theta)*D == 0 and D > 0:
        need(d[2] == 0 and d[1] > 0 and min(d[3:]) > 0, "nondegenerate-critical")
    if N != D:
        # Rigorous Cauchy tail bound; compare algebraic values by clearing B, no root rounding.
        u = max(abs(N), abs(D))
        R = div(1 + div(1, u), 2)
        M = div(1+u*R, 1-u*R)
        for n in (4, 7):
            x = q**n
            sub = sum((d[j]*x**j for j in range(1, K+1)), Z)  # @defatom
            err = M * div(x, R)**(K+1) * div(1, 1-div(x, R))
            lo, hi = max(Z, 1-sub-err), 1-sub+err
            realpow = wt(N, D, q, n)**A
            need(hi >= 0 and lo**B <= realpow <= hi**B, "fractional-moment")
        if theta == 1:
            for n in (0, 1, 2, 5):
                x = q**n
                partial = sum(d[m]*x**m for m in range(1, K+1))
                tail = div((D-N)*(-D)**K*x**(K+1), 1+D*x)  # @geotail
                need(partial+tail == 1-wt(N, D, q, n), "deficit-tail")


def charge(N, D, q, k):
    c = [U]
    for j in range(1, k+1):
        num = D*q**(j-1)-N  # @charge1
        c.append(c[-1] * div(num, 1-q**j))  # @charge2
    return c


def evalc(c, x):
    return sum((a*x**j for j, a in enumerate(c)), Z)


def ratio(N, D, q, n):
    return q*div(1+N*q**n, 1+D*q**(n+1))  # @ratio


def ratdiff(N, D, q, n):
    return div(q*(1-q)*q**n*(q*D-N), (1+D*q**(n+1))*(1+D*q**(n+2)))  # @ratdiff


def logs(N, D, k):
    return [Z] + [div((-N)**j-(-D)**j, j) for j in range(1, k+1)]  # @B


def nabla(vals):
    v = list(vals)
    while len(v) > 1:
        v = [x-y for x, y in zip(v, v[1:])]  # @nabla
    return v[0]


def elog(N, D, q, n, k):
    # exp(nabla^k b_n), with b=-log(w). Two independent integral-power computations.
    v = [div(1, wt(N,D,q,n+j)) for j in range(k+1)]
    closed = math.prod(a**((-1)**j*math.comb(k,j)) for j, a in enumerate(v))  # @elog
    for unused in range(k):
        v = [div(a,b) for a,b in zip(v,v[1:])]
    need(closed == v[0], "exp-log-difference")
    return closed


def compound(B, q):
    # Finite positive truncation. Verify exp in a formal parameter s to order 4 independently on atoms.
    L = [div(B[j],1-q**j) for j in range(1,5)]  # @Lm
    lam = dict(enumerate(L, 1))
    for j, a in lam.items():
        need(a*(1-q**j) == B[j] and a >= 0, "levy-mass")
    powers = [{0:U}]
    for r in range(1,5):
        new = {}
        for i,a in powers[-1].items():
            for j,b in lam.items():
                new[i+j] = new.get(i+j, Z) + a*b  # @diamond
        powers.append(new)
    for n in (0,1,3,4):
        b = sum(B[j]*q**(j*i) for i in range(n) for j in range(1,5))
        for s in range(5):
            # [s^k] of normalized compound generating series in the formal parameter.
            v = sum(div((-sum(L))**(s-r)*evalc_dict(powers[r], q**n),
                        math.factorial(s-r)*math.factorial(r)) for r in range(s+1))
            need(v == div((-b)**s, math.factorial(s)), "compound-normalization")


def evalc_dict(c, x):
    return sum(a*x**j for j,a in c.items())


def charge_case(N, D, q, g, finite):
    k = 22
    c = charge(N, D, q, k)
    for j in range(1,k+1):
        need(c[j]*q**j+D*c[j-1]*q**(j-1) == c[j]+N*c[j-1], "charge-fe")
    if finite is not None:
        need(c[finite] != 0 and all(a == 0 for a in c[finite+1:]), "termination")
        need(sum(c) > 0, "charge-total")
        for n in range(8):
            need(evalc(c,q**n) == sum(c)*g[n], "atomic-reconstruction")
        if finite > 0 and N > 0:
            need(all(a > 0 for a in c[:finite+1]), "finite-positive")
    else:
        # Tail majorant valid for each following ratio; no presumed rationality of C(1).
        rho = div(abs(N)+abs(D)*q**k, 1-q**(k+1))
        need(rho < 1, "tail-ratio")
        for n in (0,2,6):
            x = q**n
            rem1 = abs(c[-1])*div(rho,1-rho)
            remx = abs(c[-1])*x**k*div(rho*x,1-rho*x)
            need(abs(evalc(c,x)-g[n]*sum(c)) <= remx+g[n]*rem1, "signed-series-tail")
    if N < D and N <= 0:
        need(min(c) >= 0, "positive-upper-left")
    if 0 < N < D and finite is None:
        j = next(j for j in range(1,k+1) if D*q**(j-1) < N)
        need(min(c[:j]) > 0 and c[j] < 0, "negative-off-ray")


def finite_degree(N, D, q):
    if N == D:
        return 0
    return next((k for k in range(1,13) if D*q**k == N), None)


def base_case(N, D, p):
    q = div(1,p)
    g = moments(N,D,q,12)
    need(g[0] == 1, "normalized")
    for n in range(1,8):
        direct = math.prod(div(p**i+N,p**i+D) for i in range(n))
        need(g[n] == direct, "product")
    h = [y-x for x,y in zip(g,g[1:])]
    c = charge(N,D,q,4)
    for n in (0,1,4):
        w = wt(N,D,q,n)
        dw = div((D-N)*(1-q)*q**n, (1+D*q**n)*(1+D*q**(n+1)))
        need(hank(g,n,2) == g[n]**2*w*dw, "ordinary-minor")
        need(hank(g,n,3) == g[n]**3*closed3(N,D,p,n), "three-minor")
        r = ratio(N,D,q,n)
        need(h[n+1] == h[n]*r, "increment-ratio")
        need(hank(h,n,2) == h[n]**2*r*ratdiff(N,D,q,n), "increment-minor")
        need(hank(h,n,2) == h[n]**2*r*(ratio(N,D,q,n+1)-r), "increment-logconvex")
        if N > D:
            need((hank(h,n,2) >= 0) == (D >= p*N), "CHE-side")
            need((c[2] > 0) == (D < p*N), "signed-CHE-obstruction")
            if D >= p*N:
                push = q**n*moments(N,q*D,q,n)[n]  # @push
                need(h[n] == h[0]*push, "pushforward")
    charge_case(N,D,q,g,finite_degree(N,D,q))
    B = logs(N,D,K)
    if N < D:
        need(B[2] == div(N*N-D*D,2), "log-pole-two")
        need(min(B[1::2]) > 0 and ((min(B) >= 0) == (N+D <= 0)), "log-classification")
        if N == -D:
            need(all(v == 0 for v in B[2::2]), "even-zero")
        if N+D <= 0:
            compound(B,q)
            need(all(elog(N,D,q,0,k) >= 1 for k in (0,1,2,5)), "positive-log-differences")


class Poly:
    """Sparse Z[N,D,p,x]; use four-tuples, not numerical specialization or hashed evaluations."""
    zero = (0,0,0,0)

    def __init__(self, obj):
        self.d = obj.d if isinstance(obj, Poly) else (obj if isinstance(obj, dict) else {self.zero:obj})
        self.d = {k:v for k,v in self.d.items() if v}

    def __add__(self, other):
        p = self.d.copy()
        for k,v in Poly(other).d.items():
            p[k] = p.get(k,0) + v
        return Poly(p)

    __radd__ = __add__

    def __mul__(self, other):
        p = {}
        for a,v in self.d.items():
            for b,w in Poly(other).d.items():
                k = tuple(x+y for x,y in zip(a,b))
                p[k] = p.get(k,0) + v*w
        return Poly(p)

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + Poly(other)*(-1)

    def __rsub__(self, other):
        return Poly(other) + self*(-1)

    def __pow__(self, k):
        need(k >= 0, "polynomial-denominator")
        v = Poly(1)
        for unused in range(k):
            v = v*self
        return v


def symbolic_minor():
    N,D,p,x = [Poly({tuple(int(j==i) for j in range(4)):1}) for i in range(4)]
    num = [N+x*p**i for i in range(4)]
    den = [D+x*p**i for i in range(4)]
    common = (3,3,2,1)
    out = Poly(0)
    for perm in itertools.permutations(range(3)):
        orders = [i+j for i,j in enumerate(perm)]
        inv = sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
        term = Poly((-1)**inv)
        for i in range(4):
            multiplicity = sum(m>i for m in orders)
            term = term*num[i]**multiplicity * den[i]**(common[i]-multiplicity)
        out = out+term
    expected = p**2*x**3*(p-1)**2*(p**2-1)*(D-N)**2*(D-p*N)*(N+x)**2*(N+p*x)
    need(out.d and out.d == expected.d, "universal-polynomial-H3")
    return len(out.d)


def examples():
    q = Q(1,2)
    g = moments(Q(1,2),Q(2,3),q,5)
    need(hank(g,0,2) == Q(27,800), "example-1a")
    need(hank(g,0,3) == Q(-19683,521830400), "example-1b")
    g = moments(Q(-1,3),Q(-3,4),q,5)
    h = [y-x for x,y in zip(g,g[1:])]
    need(hank(g,0,2) == Q(-32,9), "example-2a")
    need(hank(h,0,2) == Q(-32,1053), "example-2b")
    for N,D,k,ans in ((Q(-3,4),Q(1,2),4,Q(-7,561)), (Q(-1,2),Q(1,8),6,Q(-6534920,13781735253))):
        need(nabla([1-wt(N,D,q,j) for j in range(k+1)]) == ans, "example-def-difference")
    v = elog(Z,Q(3,4),q,0,5)
    need(v == Q(8277706487337664709707,8314136012552412109375) and v < 1, "example-log")


def sectors(N,D,p):
    if N == D:
        return "BMSE"
    b = N < D <= 0
    m = N < D and N+D <= 0
    s = N < D and (N <= 0 or finite_degree(N,D,div(1,p)) is not None)
    e = p*N <= D < N
    return "".join(tag for tag,ok in zip("BMSE",(b,m,s,e)) if ok)


def exercise():
    examples()
    symbolic_minor()
    # These expectations are independent witness points, not classifications derived from f_ok.
    h = Q(1,2)
    cases = [
        (-3,1,5,h,True), (-4,1,5,h,True), (-2,1,5,h,False), (-3,1,5,U,False),
        (-4,1,5,U,False), (-3,1,5,Q(2,3),False), (-3,1,5,Q(1,3),True),
        (-4,2,5,Q(1,3),True), (-4,2,5,h,False), (-4,0,5,U,True),
        (-4,-2,5,h,True), (-4,-2,5,U,True), (1,2,5,h,False), (0,1,5,h,False),
        (-1,1,5,Q(1,7),False), (1,1,5,h,True), (1,-1,5,h,False), (0,0,5,U,True),
        (-4,1,5,Q(3,5),True), (-4,1,5,Q(2,3),False), (-4,1,5,Q(1,7),True),
    ]
    for p in (Q(2),Q(3,2),Q(4)):
        for n,d,b,t,yes in cases:
            taylor_case(Q(n,b),Q(d,b),div(1,p),t,yes)
    # I-VIII, VIIIA, axes, both diagonals, both sides and exact positive/negative rays.
    points = [
        (0,0,"BMSE"),(-3,-3,"BMSE"),(3,3,"BMSE"),(-5,-2,"BMS"),(-3,0,"BMS"),(-4,1,"MS"),
        (-3,3,"MS"),(-1,4,"S"),(0,3,"S"),(1,3,""),(1,2,"S"),(1,4,"S"),(1,5,""),
        (3,2,""),(3,0,""),(3,-1,""),(3,-3,""),(1,-3,""),(0,-3,""),
        (-3,-4,"E"),(-2,-4,"E"),(-1,-3,""),(-1,-4,""),(-2,-5,""),
    ]
    for n,d,expected in points:
        N,D = Q(n,7),Q(d,7)
        need(sectors(N,D,Q(2)) == expected, "sector-table")
        base_case(N,D,Q(2))
    for p in (Q(3,2),Q(3)):
        for n,d in ((-3,1),(1,2),(-1,-3),(-3,-4),(0,1),(2,-1)):
            base_case(Q(n,7),Q(d,7),p)
    return len(cases)*3, len(points)+12


# Each replacement changes one executable line. The unmodified tests/oracles are run in fresh children.
# Child FAIL is reserved for controlled mathematical contradictions; crashes and layout errors do not qualify.
MUTATIONS = {
    "weight": "return div(1 + D * q**n, 1 + N * q**n)",
    "gamma": "g.append(g[-1] * wt(N, D, q, n+1))",
    "det": "ans += math.prod(H[i][j] for i, j in enumerate(perm))",
    "hank": "return det([[g[n+i+j+1] for j in range(k)] for i in range(k)])",
    "h3a": "a = p * x**3 * (p-1)**2 * (p**2-1) * (D-N)**2",
    "h3b": "b = (D+p*N) * (N+x)**2 * (N+p*x)",
    "h3c": "c = (D+x)**2 * (D+p*x)**3 * (D+p**2*x)**2 * (D+p**3*x)",
    "ode1": "b = (theta*(D-N) - j*(N+D))*a[j]",
    "ode2": "c = j*N*D*prev",
    "ode3": "a.append(div(b+c, j+1))",
    "logder": "S = [(1+theta)*(-N)**j + (1-theta)*(-D)**j for j in range(k)]",
    "int": "return [Z] + [div(theta*(D-N)*v[m-1], m+1) for m in range(1, k+1)]",
    "d2": "return -div(t*(D-N)*((1+t)*N+(1-t)*D), 2)",
    "bf": "return N == D or (N < D and (1-theta)*N + (1+theta)*D < 0)",
    "defatom": "sub = sum((d[j]*x**(j+1) for j in range(1, K+1)), Z)",
    "geotail": "tail = div((D-N)*(-D)**(K+1)*x**(K+1), 1+D*x)",
    "charge1": "num = D*q**j-N",
    "charge2": "c.append(c[-1] * div(num, 1+q**j))",
    "ratio": "return q*div(1+N*q**n, 1+D*q**n)",
    "ratdiff": "return div(q*(1-q)*q**n*(D-q*N), (1+D*q**(n+1))*(1+D*q**(n+2)))",
    "B": "return [Z] + [div((-D)**j-(-N)**j, j) for j in range(1, k+1)]",
    "nabla": "v = [x+y for x, y in zip(v, v[1:])]",
    "elog": "closed = math.prod(a**math.comb(k,j) for j, a in enumerate(v))",
    "Lm": "L = [div(B[j],1+q**j) for j in range(1,5)]",
    "diamond": "new[i+j] = new.get(i+j, Z) - a*b",
    "push": "push = q**n*moments(N,D,q,n)[n]",
}


def run_child(path, opt):
    cmd = [sys.executable, "-B", "-S"] + (["-O"] if opt else []) + [str(path), "--check"]
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False, timeout=90)


def audit_children():
    path = Path(__file__)
    raw = path.read_bytes()
    text = raw.decode("ascii")
    lines = text.splitlines(True)
    need(text.endswith("\n") and "\r" not in text, "format-eol")
    need(max(len(s.rstrip("\n")) for s in lines) <= 115, "format-width")
    tree = ast.parse(text)
    banned = {getattr(ast, s) for s in ("Assert", "Div")}
    need(not any(type(n) in banned for n in ast.walk(tree)), "format-syntax")
    for opt in (False,True):
        r = run_child(path.resolve(),opt)
        need((r.returncode,r.stdout,r.stderr) == (0,b"HEALTHY\n",b""), "healthy-control")
    count = 0
    with tempfile.TemporaryDirectory() as td:
        for key,new in MUTATIONS.items():
            indexes = [i for i,s in enumerate(lines) if s.rstrip().endswith("  # @"+key)]
            need(len(indexes) == 1, "mutant-target-"+key)
            i = indexes[0]
            before = lines[i]
            indent = before[:len(before)-len(before.lstrip())]
            changed = lines[:]
            changed[i] = indent + new + "\n"
            need(before.partition("  # @")[0].strip() != new and
                 sum(a != b for a,b in zip(lines,changed)) == 1, "physical-mutation")
            dst = Path(os.path.join(td,key+".py"))
            dst.write_bytes("".join(changed).encode("ascii"))
            prev = b""
            for opt in (False,True):
                r = run_child(dst,opt)
                need(r.returncode == 7 and not r.stderr and r.stdout.startswith(b"FAIL ") and
                     r.stdout.count(b"\n") == 1, "mutant-survived-or-crashed-"+key)
                need(not prev or prev == r.stdout, "mutant-mode-disagreement-"+key)
                prev = r.stdout
            count += 1
    need(count >= 25, "mutation-count")
    return count


def main(args):
    cases, grid = exercise()
    if args == ["--check"]:
        print("HEALTHY")
        return
    need(not args, "arguments")
    mutants = audit_children()
    print("PASS: exact power tuples=%d, Taylor orders=1..12, whole-square cases=%d" % (cases,grid))
    print("PASS: normalized H3 in Z[N,D,p,x]; %d nonzero numerator monomials" % symbolic_minor())
    print("PASS: signed moments, formal compound laws, ordinary/increment Hankels and all section 7 values")
    print("PASS: %d physical single-line mutants; %d semantic rejections; two controls" % (mutants,2*mutants))


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Reject as problem:
        print("FAIL " + str(problem))
        sys.exit(7)
