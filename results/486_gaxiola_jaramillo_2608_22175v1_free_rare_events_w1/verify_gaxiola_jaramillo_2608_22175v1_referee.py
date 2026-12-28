"""Independent finite certificates for the free Bernoulli referee report. CPython stdlib only."""
import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(x, label):
    if not x:
        raise ValueError("CHECK:" + label)


def div(x, y):
    return F(x) * F(y) ** -1


def bernoulli_cumulants(p, n):
    # R(w) = sum k[j] w^(j-1); solve Bernoulli quadratic coefficient by coefficient.
    k = [0, p]
    for j in range(2, n + 1):
        z = sum(k[a] * k[j - a] for a in range(1, j))
        k.append(k[j - 1] - z)  # M01
    return k


def moment(k, n):
    # M=1+x M R(xM); independent ordered gap count around first NC block.
    m = [1]
    for j in range(1, n + 1):
        powers = [1] + [0] * j
        acc = 0
        for b in range(1, j + 1):
            powers = [sum(powers[i-h] * m[h] for h in range(min(i, len(m)-1)+1)) for i in range(j+1)]
            acc += k[b] * powers[j-b]  # M02
        m.append(acc)
    return m


def cases():
    # Compressed arrays: (multiplicity, probability). No numerical square roots.
    return [[(1, F(0))], [(1, F(1))], [(1000, F(1))], [(1, F(1, 1000))],
            [(1000, F(1, 1000))], [(10**9, F(1, 10**6))],
            [(1, F(1)), (999 * 10**6, F(1, 10**6))],
            [(1, F(999, 10**6)), (10**6, F(1, 10**12)), (5, F(0))],
            [(1000, F(1, 10**6))], [(1, F(1, 3)), (2, F(1, 3))]]


def cumulants():
    for p in [F(0), F(1), F(1, 3), F(1, 1000), F(31, 32)]:
        k = bernoulli_cumulants(p, 9)
        ck(moment(k, 9) == [1] + [p]*9, "Bernoulli NC inversion")
        third = p*(1-p)*(1-2*p)  # M03
        fourth = p*(1-p)*(1-5*p+5*p*p)  # M04
        ck(k[3:5] == [third, fourth], "third and fourth")
    for array in cases():
        l = sum(n*p for n, p in array)
        s2 = sum(n*p*p for n, p in array)  # M05
        k = [sum(n*bernoulli_cumulants(p, 4)[i] for n, p in array) for i in range(5)]
        raw = moment(k, 4)
        ck(raw[2]-l*l == l-s2 and k[1] == l, "two cumulants")
        wm = moment([0]+[l]*4, 4)
        nar = l+6*l*l+6*l**3+l**4  # M06
        ck(wm[4] == nar and (wm[2]-raw[2])*F(1, 2) == s2*F(1, 2), "Poisson, log sign")
        # Independently expand -integral H through z^-4 and compare potential moment coefficients.
        # Inverted v = e + (1+l)e^2 + ((1+l)^2+l-t*S)e^3 + O(e^4), e=1/z.
        third = sum(n*p**3 for n, p in array)
        fourth = sum(n*p**4 for n, p in array)
        log3 = (1+l)*s2-F(2, 3)*third
        log4 = F(1, 2)*s2*(3*(1+l)**2+2*l-s2)-(2*(1+l)+F(1, 2))*third+F(5, 4)*fourth
        ck(3*log3 == wm[3]-raw[3] and 4*log4 == wm[4]-raw[4], "integrated Laurent orders 3,4")
        if 0 < l < 1:
            cond = div(div(raw[2], l)-1, l)  # M07
            ck(cond == 1-div(s2, l*l), "conditional second moment")


def transforms():
    for v in (F(1, 8), F(-1, 7), F(2, 11)):
        t = F(1, 2)
        c = 1 + F(1 if v < 0 else -1, 80)
        y = div(1-c, c*c)  # M08
        p = div(y, t*v*(1+v))
        ck(0 < p < 1 and c == 1-y*c*c, "Catalan sign")
        cp = -div(c*c, 1+2*y*c)  # M09
        ck(cp*(1+2*y*c)+c*c == 0, "implicit C derivative")
        w = div(v, 1+v)  # M10
        wp = div(1, (1+v)**2)  # M11
        ck(div(w, 1-w) == v and wp == (1-w)**2, "Mobius inverse and derivative")
        k = div(1, w) + p*(1+v)*c
        r = k-div(1, w)
        ck(t*w*r*r+(1-w)*r == p, "interpolating quadratic")
        rdot = -div(w*r*r, 2*t*w*r+1-w)
        kt = p*p*v*(1+v)**2*cp  # M12
        ck(kt == rdot, "K t-derivative from independent quadratic")
        kv = -div(1, v*v)+p*c+p*(1+v)*cp*t*p*(1+2*v)
        vz = div(1, kv)
        vt = -div(kt, kv)  # M13
        hp = p*p*v*cp  # M14
        ck(wp*vt == -hp*vz and wp*kt == hp, "integrated identity z derivative and sign")
        r0 = div(p, 1-w)
        k0 = 1+p+div(1, v)+p*v  # M15
        ck(k0 == div(1, w)+r0, "Poisson inverse at t=0")
        b = t*p
        rb = b*(1+v)*c  # M16
        z = div(1, w)+rb
        ck(w*z*(z-1) == z-1+b, "physical Bernoulli t=1, numerator sign")
    # Near -1 let u=v+1; Kdot/p^2 = (-1+u)*u^2*C'(tp*(-1+u)*u).
    # Since C'(0)=-1, the first nonzero u-coefficient is 1. Test by coefficient convolution.
    p, t = F(2, 5), F(3, 7)
    ds = [-1, -4*t*p, 4*t*p-15*(t*p)**2]
    kdot = [0, 0] + [p*p*(-ds[i]+(ds[i-1] if i else 0)) for i in range(3)]
    ck(kdot[:2] == [0, 0] and kdot[2] == p*p, "removable pole and its value")


def constants():
    d = F(6, 7)
    cpmax = div(4, d*(1+d)**2)  # M17
    ck(d*d < F(3, 4) and 1 < cpmax < 2, "sqrt and Catalan regular bound")
    h = F(1, 4)
    err = div(5+2*h, (1-h)**2)  # M18
    ck(err == F(88, 9) and err < 10, "one-trial max slope")
    for q in (F(1, 1000), F(1, 32), F(1), F(2), F(8), F(1000)):
        l = q*q
        r = div(2, q)
        maxs = div(l, 24*(1+r)**2)
        arc = l-div(1, r*r)-6*maxs*(1+r)**2  # M19
        ck(arc == l*F(1, 2), "strict lower arc margin")
        pert = 2*maxs*r*(1+r)**2  # M20
        ck(pert == q*F(1, 6), "width perturbation")
        thm = div(l, 32*(q+2))  # M21
        ths = div(l*l, 24*(q+2)**2)  # M22
        ck(thm*r*(1+r) == F(1, 16) and ths == maxs, "regular thresholds")
        low = div(min(l*l, l), 9216)  # M23
        ck(min(thm**2, ths) >= low and (q != 1 or thm**2 == low), "threshold 9216")
        ck(min(2*q, 3*q**3)*q <= 30000*low, "coarse final bound")
        sm = div(1, 32*q)
        ym = min(1, l)*sm*(1+sm)  # M24
        pm = 2*min(l, l*l)*(1+sm)**2  # M25
        ck(ym <= F(33, 1024) and (q != 1 or ym == F(33, 1024)), "ray input")
        ck(pm <= 3*l and (q != 1 or pm == F(1089, 512)), "ray perturbation")
        main = 64*q*sm-1  # M26
        rem = 4*l*sm*sm  # M27
        ck(main == 1 and rem == F(1, 256), "Rouche gap")
    y = F(33, 1024)
    der = (1-4*y)**-2-1  # M28
    ck(der == F(15807, 49729) and der < F(1, 2), "derivative remainder")
    e = F(1, 256)
    loss = (1+e)**2*F(1, 4)+((1+e)**2-1)*F(1, 2)  # M29
    ck(loss == F(67075, 262144) and loss < F(3, 10), "integrated ray error")
    bound = div(F(1, 2)-F(3, 10), 64)  # M30
    ck(bound == F(1, 320) and bound > F(1, 512), "320 then 512")
    cats = [1]
    for k in range(1, 28):
        c = math.comb(2*k, k) // (k+1)  # M31
        ck(c == sum(cats[j]*cats[k-1-j] for j in range(k)) and c <= 4**(k-1), "Catalan recurrence")
        cats.append(c)
    # Substitution u=sin(theta) on [0,pi/2]; integral before 1/(2*pi) is 8 int u^2.
    area = 2*2*2*div(1, 2+1)  # M32
    ck(area == F(8, 3) and area*F(1, 2) == F(4, 3), "semicircle constant without pi")
    ck(2*F(1, 3)*4 == area, "mean absolute semicircle")


def binomial():
    for n in (2, 3, 7, 30):
        for p in (F(0), F(1, n), F(2, 7), F(n-1, n), F(99, 100), F(1)):
            mid = 1+(n-2)*p  # M33
            rad = 4*(n-1)*p*(1-p)  # M34
            for z in (F(-2), F(0), F(2, 5), F(n), F(n+3)):
                a = z*(z-n)  # M35
                b = (n-2)*z+n-n*n*p  # M36
                c = -(n-1)  # M37
                ck(b*b-4*a*c == n*n*((z-mid)**2-rad), "discriminant polynomial")
                for w in (F(1, 9), F(-2, 3)):
                    rr = div(z-div(1, w), n)
                    ck(a*w*w+b*w+c == n*n*w*(w*rr*rr+(1-w)*rr-p), "inverse elimination")
            # Physical square root asymptotic to z; residues by limiting numerator values.
            b0, bn = n-n*n*p, (n-2)*n+n-n*n*p
            res0 = div(-b0-abs(b0), -2*n)  # M38
            resn = div(-bn+abs(bn), 2*n)  # M39
            ck(res0 == max(0, 1-n*p) and resn == max(0, 1-n*(1-p)), "physical atoms")
            ck((n-mid)**2-rad == (n-1-n*p)**2 and mid*mid-rad == (1-n*p)**2, "edge thresholds")
        speed = 1-F(1, n)  # M40
        ck(speed*n == n-1, "homogeneous small-intensity variance")
    # Algebra of the small-intensity Cauchy decomposition, using an exact two-point conditional law.
    for q in (F(1, 5), F(1, 17)):
        l = q*q
        Z = F(80)
        z = 1+l+q*Z  # M41
        g = sum(div(1, 2*(Z+q-u)) for u in (-1, 1))
        raw = div(1-l, z)+sum(div(l, 2*(z-1-q*u)) for u in (-1, 1))
        ck(raw == div(1-l, z)+q*g, "conditional transform coefficient and shift")
        v = div(raw, 1-raw)
        ck(div(1, q*v) == div(1-raw, q*raw), "shape variable")
    # Unexpanded t=1 identity tested at independent rational C-values and total sum fixed by scaling.
    q = F(1, 3)
    v = F(2, 7)
    V = q*v
    a = [F(1, 5), F(4, 5)]
    c = [F(19, 20), F(28, 31)]  # treat these as free indeterminates in the purely algebraic rescaling
    p = [q*q*x for x in a]
    z = 1+div(1, v)+(1+v)*sum(x*y for x, y in zip(p, c))
    Z = div(z-1-q*q, q)
    rhs = div(1, V)+(q+V)*sum(x*y for x, y in zip(a, c))  # M42
    ck(Z+q == rhs, "unexpanded shape rescaling")


def atan_small(x):
    # Alternating Taylor bracket, include the first neglected term.
    summ = sum(div((-1)**k*x**(2*k+1), 2*k+1) for k in range(32))
    nxt = div(x**65, 65)
    return min(summ, summ+nxt), max(summ, summ+nxt)


def add(i, j):
    return i[0]+j[0], i[1]+j[1]


def scale(k, i):
    return min(k*i[0], k*i[1]), max(k*i[0], k*i[1])


def angle(x):
    # Reduce around pi/4 when x > 1/2. Machin's identity gives pi/4 without circularity.
    if x <= F(1, 2):
        return atan_small(x)
    pi4 = add(scale(4, atan_small(F(1, 5))), scale(-1, atan_small(F(1, 239))))
    return add(pi4, atan_small(div(x-1, x+1)))


def one_trial():
    for k in (F(9, 8), F(5, 4), F(4, 3), F(5, 3)):
        h = div(2*(k*k-1), k*k+1)  # M43
        p = h*h
        a, b = 1+p, 2*h
        sn, cs = div(2*k, 1+k*k), div(1-k*k, 1+k*k)
        ck(0 < h < 1 and 2*cs == -h, "cost cutoff")
        beta = div(1-h, 1+h)  # M44
        j = F(1, 2)-div(a, b*b)  # M45
        rational = -div(sn*cs, 2)+div(sn, b)  # M46
        term = div(2*(1-p), b*b)  # M47
        closed = add(add(scale(2*j, angle(k)), (rational, rational)), scale(term, angle(beta*k)))
        # Independent interval quadrature in t=tan(theta/2); three positive monotone factors.
        # Round each bound outward to avoid large denominators. Exact bracket for the normalized cost.
        n, unit = 192, 10**10
        dt = div(k, n)
        lo, hi = 0, 0
        for i in range(n):
            u, v = i*dt, (i+1)*dt
            def gap(x):
                den = (1+h)**2+(1-h)**2*x*x
                return 1-div(1+x*x, den)
            small = div(8*u*u, (1+v*v)**3)*gap(v)*dt  # M48
            large = div(8*v*v, (1+u*u)**3)*gap(u)*dt  # M49
            ck(0 <= small <= large, "cell ordering")
            lo += math.floor(small*unit)
            hi += math.ceil(large*unit)
        ck(div(lo, unit) < closed[0] <= closed[1] < div(hi, unit), "closed form vs enclosure")
        ck(hi-lo < div(unit, 20), "interval mesh width")
        # Exact differentiated primitive at interior rational half angles; not merely interval overlap.
        for t in (F(1, 5), F(2, 3), F(1), k):
            sn, cs = div(2*t, 1+t*t), div(1-t*t, 1+t*t)
            prim = j-div(2*cs*cs-1, 2)+div(cs, b)
            prim += term*div(beta*(1+t*t), 2*(1+beta*beta*t*t))  # M50
            ck(prim == sn*sn*(1-div(1, a+b*cs)), "primitive derivative exactly")
        # Compare expectation and doubled upper tail at law level via the equal-mean identity.
        ck(a-b == (1-h)**2 and a+b == (1+h)**2 and a*a-b*b == (1-p)**2, "density substitution")


GROUPS = {"cumulants": cumulants, "transforms": transforms, "constants": constants,
          "binomial": binomial, "one_trial": one_trial}


# Each mutation changes one mathematics-bearing source line, not the checker or its expected label.
EDITS = [
    ("- z", "+ z"), ("j-b]", "b-1]"), ("1-2*p", "1+2*p"), ("5*p*p", "4*p*p"),
    ("n*p*p", "n*p"), ("6*l**3", "5*l**3"), ("l)-1", "l)+1"),
    ("1-c", "c-1"), ("-div", "div"), ("1+v", "1-v"), ("**2", "**3"),
    ("(1+v)**2", "(1+v)"), ("-div", "div"), ("p*p*v", "p*v"),
    ("+p*v", "-p*v"), ("1+v", "1-v"),
    ("div(4,", "div(8,"), ("5+2*h", "5+h"), ("-6*maxs", "-5*maxs"), ("2*maxs", "3*maxs"),
    ("32*(", "31*("), ("24*(", "23*("), ("9216", "9215"), ("1+sm", "1-sm"),
    ("1+sm", "1-sm"), ("64*q", "63*q"), ("4*l", "3*l"), ("1-4*y", "1-3*y"),
    ("F(1, 4)", "F(1, 3)"), ("64)", "65)"), ("(k+1)", "(k+2)"), ("2+1", "2+2"),
    ("n-2", "n-1"), ("n-1", "n+1"), ("z-n", "z+n"), ("n*n*p", "n*p"), ("-(n-1)", "-(n+1)"),
    ("-abs", "+abs"), ("+abs", "-abs"), ("1-F", "1+F"), ("1+l", "1-l"), ("q+V", "q-V"),
    ("k*k-1", "k*k+1"), ("1-h", "1+h"), ("-div", "+div"), ("-div", "div"), ("2*(1-p)", "2*(1+p)"),
    ("8*u*u", "16*u*u"), ("8*v*v", "4*v*v"), ("term*div", "-term*div")
]


def source_check(raw):
    ck(raw.isascii() and raw.endswith(b"\n") and b"\r" not in raw and not raw.startswith(b"#!"), "text shape")
    ck(max(map(len, raw.splitlines())) <= 115, "width")
    for node in ast.walk(ast.parse(raw)):
        ck(not isinstance(node, (ast.Div, ast.Assert)), "no division or optimized checks")
        if isinstance(node, ast.Constant):
            ck(type(node.value).__name__ not in ("float", "complex"), "no inexact literals")


def mutants(raw):
    src = raw.decode("ascii").splitlines(keepends=True)
    ck(len(EDITS) == 50, "physical mutant count")
    with tempfile.TemporaryDirectory() as tmp:
        for j, (old, new) in enumerate(EDITS, 1):
            tag = "# M%02d" % j
            ix, = [i for i, line in enumerate(src) if line.rstrip().endswith(tag)]
            ck(src[ix].count(old) == 1, "unique mutation " + tag)
            rev = src[:]
            rev[ix] = rev[ix].replace(old, new)
            ck(sum(a != b for a, b in zip(src, rev)) == 1, "single-line mutation")
            path = Path(tmp).joinpath("mutant_%02d.py" % j)
            path.write_bytes("".join(rev).encode("ascii"))
            name = list(GROUPS)[sum(j > n for n in (7, 16, 32, 42))]
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                run = subprocess.run([sys.executable] + flags + [str(path), "--group", name],
                                     capture_output=True, check=False)
                ck(run.returncode != 0 and b"ValueError: CHECK:" in run.stderr, "survivor/crash " + tag)
    print("physical mutations=50; expected mathematical failures: -B -S=50/50; -B -S -O=50/50")


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--group":
        GROUPS[sys.argv[2]]()
        return
    mode = sys.argv[1] if len(sys.argv) == 2 else "--all"
    ck(len(sys.argv) <= 2 and mode in ("--all", "--plain", "--mutations", "--self-test"), "arguments")
    raw = Path(__file__).read_bytes()
    source_check(raw)
    print("CPython %s; ASCII/LF/width/AST gates PASS" % sys.version.split()[0])
    if mode in ("--all", "--plain"):
        for name, test in GROUPS.items():
            test()
            print(name + ": PASS")
    if mode in ("--all", "--mutations", "--self-test"):
        mutants(raw)
    print("PASS: finite exact certificates only; global analytic proofs are in the report.")


if __name__ == "__main__":
    main()
