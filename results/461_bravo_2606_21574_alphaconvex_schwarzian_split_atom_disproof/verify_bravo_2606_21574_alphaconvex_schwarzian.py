"""Exact rational companion. Run with -B -S, optionally -O and/or --mutations."""
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from math import comb
from pathlib import Path


class Failed(Exception):
    pass


def need(ok, message):
    if not ok:
        raise Failed(message)


def mul(a, b, degree):
    return [sum(a[i] * b[k-i] for i in range(k+1)) for k in range(degree+1)]


def power(a, b):
    # Unit series: A (A^b)' = b A' A^b.
    need(a[0] == 1, "unit constant")
    v = [Q(1)]
    for k in range(1, len(a)):
        v.append(Q(sum(((b+1)*i-k)*a[i]*v[k-i] for i in range(1, k+1)), k))
    return v


def quotient(a, b):
    v = []
    for k in range(len(a)):
        v.append(Q(a[k] - sum(b[i]*v[k-i] for i in range(1, k+1)), b[0]))
    return v


def deriv(a):
    return [(i+1)*x for i, x in enumerate(a[1:])]


def schwarz(a):
    f1 = deriv(a)
    p = quotient(deriv(f1), f1)
    return [x - Q(y, 2) for x, y in zip(deriv(p), mul(p, p, len(p)-2))]


def disk(n, moments):
    # exp(2n sum m_j z^j/j) is the integrand with the monomial removed.
    g = [Q(1)]
    for k in range(1, len(moments)+1):
        g.append(Q(2*n*sum(moments[j-1]*g[k-j] for j in range(1, k+1)), k))
    integrated = [Q(n*x, n+k) for k, x in enumerate(g)]
    return [Q(0)] + power(integrated, Q(1, n))


def target(n):
    return 2*(3-Q(1, n))*(1-Q(1, n))


def disk_checks():
    for n in range(1, 22):
        for w in (Q(0), Q(1, 5), Q(1, 2), Q(4, 5), Q(1)):
            moments = [w+(1-w)*(-1)**j for j in range(1, 9)]
            f = disk(n, moments)
            s = schwarz(f)[0]
            expect = Q(6*n, n+2)*(moments[1]-Q(2*n, n+1)*moments[0]**2)
            need(s == expect, "origin formula")
            if w == 1:
                need(s == Q(-6*n*(n-1), (n+1)*(n+2)), "one-atom sign")
            if w == Q(1, 2):
                need(s == Q(6*n, n+2), "antipodes")
                need((s > target(n)) == (n <= 3), "origin comparison")
    # k_2: (k_2)' = (1-z)^(-5/2) (1-z/3)^(-1/2).
    s = schwarz(disk(2, [1]*12))
    for j, coeff in enumerate(s):
        mixed = sum(Q(1, 3**(k+1)) for k in range(j+1))
        expected = -Q(5*(j+1), 8)+Q(3*(j+1), 8*3**(j+2))-Q(5, 4)*mixed
        need(coeff == expected < 0, "Koebe Taylor")
    for r in (Q(0), Q(1, 7), Q(2, 3), Q(14, 15)):
        sk = -Q(3*r*r-16*r+18, 2*(3-r)**2*(1-r)**2)
        gap = Q((1-r)**2*(27+4*r-3*r*r), 2*(3-r)**2)
        need(target(2) + (1-r*r)**2*sk == gap > 0, "radial factorization")
    # Independent closed form z(1-z^2)^(-1/2).
    even = disk(2, [int(k % 2 == 0) for k in range(1, 13)])
    for j, coeff in enumerate(even):
        k = (j-1)//2
        expect = Q(comb(2*k, k), 4**k) if j % 2 else 0
        need(coeff == expect, "antipodal Taylor")


def cluster(n, atoms):
    # y=i/t. The real series in y encodes all complex phases.
    m = 6
    b = 2-Q(1, n)
    a = [1]+[0]*m
    for x, w in atoms:
        base = [1, -x]+[0]*(m-1)
        a = mul(a, power(base, -2*n*w), m)
    j = [Q((2*n-1)*v, 2*n-1+k) for k, v in enumerate(a)]
    f = power(j, Q(1, n))
    v = [Q((b+k)*a0, b) for k, a0 in enumerate(f)]
    ratio = quotient([k*d for k, d in enumerate(v)], v)
    p = [-q for q in ratio]
    p[0] -= b+1
    p2 = mul(p, p, m)
    result = [-4*(k+1)*p[k]-2*p2[k] for k in range(m+1)]
    variance = sum(w*x*x for x, w in atoms)
    need(sum(w*x for x, w in atoms) == 0, "centering")
    need(a[:3] == [1, 0, n*variance], "integrand variance")
    need(f[2] == Q(2*n-1, 2*n+1)*variance, "second root coefficient")
    gain = Q(8*(2-b)*(b+2)*(2*n-1)*variance, b*(2*n+1))
    need(result[:3] == [-target(n), 0, gain], "signed Schwarzian expansion")
    need(gain > 0, "strict gain")
    return result


def cluster_checks():
    configs = [
        [(-1, Q(1, 2)), (1, Q(1, 2))],
        [(-2, Q(1, 3)), (1, Q(2, 3))],
        [(-1, Q(1, 4)), (0, Q(1, 2)), (1, Q(1, 4))],
        [(-3, Q(1, 4)), (0, Q(1, 2)), (3, Q(1, 4))],
        [(-2, Q(1, 4)), (-1, Q(1, 3)), (2, Q(5, 12))],
    ]
    for n in list(range(1, 22))+[Q(5, 4), Q(13, 6), 50, 100]:
        for atoms in configs:
            r = cluster(n, atoms)
            reflected = cluster(n, [(-x, w) for x, w in atoms])
            need(all(v == (-1)**k*reflected[k] for k, v in enumerate(r)), "reflection")
            scale = cluster(n, [(2*x, w) for x, w in atoms])
            need(all(v*2**k == scale[k] for k, v in enumerate(r)), "dilation")


def terms(n, t, length):
    for k in range(length):
        yield Q((-1)**k*comb(n+k-1, k), (2*n+2*k-1)*t**(2*n+2*k-1))


def bounds(n, t, h):
    # Actual finite disk, Q_h=t^2+1-h*t. Here alpha=1/n and n>=2.
    d = 1-h*t
    q = t*t+d
    a = Q(d**(n-1), q**n)
    p = -Q((n-1)*h, d)-Q(n*(2*t-h), q)
    pp = -Q((n-1)*h*h, d*d)-Q(n*(2*q-(2*t-h)**2), q*q)
    seq = list(terms(n, t, 19))
    need(seq[0] == Q(1, (2*n-1)*t**(2*n-1)), "leading integral")
    for k in range(18):
        ratio = -Q((n+k)*(2*n+2*k-1), (k+1)*(2*n+2*k+1)*t*t)
        need(seq[k+1] == seq[k]*ratio and -1 < ratio < 0, "alternating ratio")
    loss = Q(h, 2*(1+t*t)**(n-1))
    lo = sum(seq[:18])-loss
    need(0 < lo < sum(seq), "positive enclosure")
    cap = (2*t-h*t*t)**2*(pp-Q(p*p, 2)+Q((1-Q(1, n*n))*a*a, 2*lo*lo))
    # Independent original-coordinate jets and disk metric (no taking roots).
    z = 1-h*t
    c = 1-Q(h*h, 2)
    den = 1-2*c*z+z*z
    ds = 2*(z-c)
    l1 = Q(n-1, z)-Q(n*ds, den)
    l2 = -Q(n-1, z*z)-Q(n*(2*den-ds*ds), den*den)
    need(q*h*h == den and a == h**(2*n)*Q(z**(n-1), den**n), "finite disk integrand")
    need(p == -h*l1 and pp == h*h*l2, "jet change of variables")
    need((1-z*z)**2 == (h*(2*t-h*t*t))**2, "disk metric")
    need(lo == sum(seq[:18])-Q(h*(1+t*t), 2*(1+t*t)**n), "tail loss")
    return -cap-target(n)


def witnesses():
    h = Q(1, 2**48)
    for n, t, lower, upper in [(2, 4, 303, 304), (10, 4, 77, 78)]:
        gap = bounds(n, t, h)
        need(Q(lower, 1000) < gap < Q(upper, 1000), "finite gap certificate")
    for n, lower, upper in [(50, 306, 307), (100, 154, 155)]:
        gap = bounds(n, 32, h)
        need(Q(lower, 10**6) < gap < Q(upper, 10**6), "large-index certificate")


def check():
    disk_checks()
    cluster_checks()
    witnesses()

# PHYSICAL_VARIANTS
CHANGES = [
    ("((b+1)*i-k)", "((b+2)*i-k)"),
    ("2*n*sum(moments", "3*n*sum(moments"),
    ("Q(n*x, n+k)", "Q(n*x, n+2*k)"),
    ("power(integrated, Q(1, n))", "power(integrated, Q(2, n))"),
    ("x - Q(y, 2)", "x + Q(y, 2)"),
    ("(i+1)*x for i", "(i+2)*x for i"),
    ("a[k] - sum(b[i]", "a[k] + sum(b[i]"),
    ("3-Q(1, n)", "3+Q(1, n)"),
    ("(1-Q(1, n))", "(1+Q(1, n))"),
    ("b = 2-Q(1, n)", "b = 2+Q(1, n)"),
    ("[1, -x]+", "[1, -2*x]+"),
    ("power(base, -2*n*w)", "power(base, -n*w)"),
    ("Q((2*n-1)*v, 2*n-1+k)", "Q((2*n-1)*v, 2*n-1+2*k)"),
    ("f = power(j, Q(1, n))", "f = power(j, Q(1, n+1))"),
    ("Q((b+k)*a0, b)", "Q((b+2*k)*a0, b)"),
    ("[k*d for k", "[2*k*d for k"),
    ("p = [-q for q", "p = [q for q"),
    ("p[0] -= b+1", "p[0] -= b-1"),
    ("-4*(k+1)*p[k]", "-4*(k+2)*p[k]"),
    ("-2*p2[k]", "-3*p2[k]"),
    ("comb(n+k-1, k),", "comb(n+k, k),"),
    ("(-1)**k*comb(n+k-1, k)", "1**k*comb(n+k-1, k)"),
    ("(2*n+2*k-1)*t**", "(2*n+2*k+1)*t**"),
    ("t**(2*n+2*k-1))", "t**(2*n+2*k))"),
    ("d = 1-h*t", "d = 1+h*t"),
    ("q = t*t+d", "q = t*t+2*d"),
    ("Q(d**(n-1), q**n)", "Q(d**n, q**n)"),
    ("-Q((n-1)*h, d)", "-Q(n*h, d)"),
    ("-Q(n*(2*t-h), q)", "-Q(n*(2*t+h), q)"),
    ("-Q((n-1)*h*h, d*d)", "-Q((n+1)*h*h, d*d)"),
    ("(2*q-(2*t-h)**2)", "(2*q+(2*t-h)**2)"),
    ("loss = Q(h, 2*", "loss = Q(h, 3*"),
    ("lo = sum(seq[:18])-loss", "lo = sum(seq[:17])-loss"),
    ("cap = (2*t-h*t*t)**2", "cap = (t-h*t*t)**2"),
    ("pp-Q(p*p, 2)", "pp+Q(p*p, 2)"),
    ("(1-Q(1, n*n))*a*a", "(1+Q(1, n*n))*a*a"),
    ("2*lo*lo))", "3*lo*lo))"),
]


def mutations():
    src = Path(__file__).read_bytes().decode("ascii")
    core, marker, tail = src.partition("# PHYSICAL_VARIANTS")
    flags = ["-B", "-S"] + ["-O"]*int(bool(sys.flags.optimize))
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(CHANGES):
            need(core.count(old) == 1, "ambiguous edit " + str(i+1))
            path = Path(tmp, "variant_%02d.py" % (i+1))
            data = (core.replace(old, new, 1) + marker + tail).encode("ascii")
            path.write_bytes(data)
            got = subprocess.run([sys.executable]+flags+[str(path)], capture_output=True, check=False)
            ok = got.returncode == 1 and got.stdout.startswith(b"FAIL: ") and got.stderr == b""
            need(ok, "survived or invalid edit %d: %r %r" % (i+1, got.stdout, got.stderr))
    print("Mutation variants killed: %d/%d (physical files, mathematical checks)." % (len(CHANGES), len(CHANGES)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    need(args in ([], ["--mutations"]), "arguments")
    check()
    print("PASS disk jets: antipodes, one atom, Koebe index two and its exact norm factorization.")
    print("PASS cluster jets: five centered laws, reflection and scale, 25 reciprocal parameters.")
    print("PASS strict finite disk witnesses: n=2,10,50,100; rational integral enclosures.")
    if args:
        mutations()


if __name__ == "__main__":
    try:
        main()
    except Failed as error:
        print("FAIL: " + str(error))
        sys.exit(1)
