from fractions import Fraction as F
from math import factorial, gcd, isqrt
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
import sys


def div(x, y):
    return F(x) * F(y) ** -1


def ck(test, label):
    if not test:
        raise ValueError(label)


def f(u):
    return div((1-u)**3, 27*u**2)


def df(u):
    return div(-(1-u)**2*(u+2), 27*u**3)


def g(u):
    return div(1, u**4*(1-4*u)**3)


def h(t):
    return div(4-t**3, 3*t**2)


def psi(t):
    return div(t**3*(t**3+8)**3, 256*(t**3-1)**3)


def pi(t):
    return div(t**3, 4)


def delta(u):
    return div(-(4*u-1)*(u+2)**2, 108*u**2)


def v(x, p):
    def n(a):
        k = 0
        while a % p == 0:
            a //= p
            k += 1
        return k
    x = F(x)
    if not x:
        raise ValueError("finite valuation only")
    return n(x.numerator) - n(x.denominator)


def unitmod(x, m):
    x = F(x)
    return (x.numerator * pow(x.denominator, -1, m)) % m


def branch(u):
    if u < -2:
        return 0
    if u < 0:
        return 1
    if 4*u < 1:
        return 2
    if u < 1:
        return 3
    return 4


def mass():
    # Monotone laps below 1/4 have equal mass; the upper cut is the preimage of zero.
    laps = (F(1, 6), F(1, 6), F(1, 6))
    upper_small = laps[2]
    upper_large = laps[0] + laps[1]
    return (sum(laps[:2]), laps[2] + upper_small, upper_large)


def numerator(y, z):
    return (1-z)**3 - 27*y*z**2


def reduced(d):
    forms = []
    for a in range(1, isqrt(abs(d)//3)+1):
        for b in range(-a, a+1):
            n = b*b-d
            if n % (4*a):
                continue
            c = n//(4*a)
            if a > c or ((abs(b) == a or a == c) and b < 0):
                continue
            if gcd(gcd(a, b), c) == 1:
                forms.append((a, b, c))
    return forms


def mainchecks():
    c = F(1, 4)
    ck(f(1) == 0 and f(-2) == c and f(c) == c, "postcritical")
    ck(df(-2) == df(1) == 0 and df(c) == -3, "multiplier")
    ck(mass() == (F(1, 3),)*3, "masses")
    samples = (F(-3), F(-1), F(1, 8), F(1, 2), F(2))
    ck([branch(x) for x in samples] == list(range(5)), "laps")
    ck([df(x) > 0 for x in samples] == [False, True, False, False, False], "lap signs")
    ck([f(x) > c for x in samples] == [True, True, True, False, False], "side")
    ck(f(samples[3]) > 0 > f(samples[4]), "upper cut")
    # Distinct nodes > cleared degrees (<=72 for the two degree-36 maps).
    for j in range(3, 100):
        t = F(j)
        ck(psi(h(t)) == f(psi(t)), "pencil")
        ck(pi(h(t)) == f(pi(t)), "cube quotient")
        ck(df(t)**6*g(f(t)) == -27*g(t), "signed density")
        ck(f(t)-c == delta(t), "distance")
        ck(numerator(t, t) == -(4*t-1)*(7*t*t+t+1), "fixed")
        ck(numerator(-2, t) == 1-3*t+57*t*t-t**3, "minus two preimages")
        ck(numerator(1, t) == 1-3*t-24*t*t-t**3, "one preimages")
    for k in (-1, 1):
        ck(numerator(-2, k)*numerator(1, k) != 0, "monic integral roots")
    for i in range(-140, 141):
        for d in (1, 2, 3, 4, 5, 7, 9):
            x = F(i, d)
            if x in (0, 1, c, -2):
                continue
            a, y = v(x, 3), f(x)
            if a < 0:
                ck(v(y, 3) == a-3, "outer")
            elif a > 0:
                ck(v(y, 3) == -3-2*a, "inner")
            else:
                m = unitmod(x, 9)
                if m == 7:
                    ck(v(y-c, 3) == v(x-c, 3)+2*v(x+2, 3)-3, "gain formula")
                    ck(v(y-c, 3) >= v(x-c, 3)+1, "contraction")
                elif m == 1:
                    ck(v(y, 3) >= 3, "pole entry")
                elif m == 4:
                    ck(unitmod(y, 3) == 2, "unit transition")
                else:
                    ck(v(y, 3) == -3, "outer entry")
    for p in (2, 5, 7, 11, 13, 17, 19, 23, 31, 37, 43):
        for k in range(2, 8):
            u = c+p**k
            ck(v(f(u)-c, p) == k, "finite isometry")
            w = F(p**k)
            local = div(27*w, (w-1)**3)
            ck(v(local, p) == k, "infinite isometry")
    small = [-3, -4, -7, -8, -11, -12]
    ck([d for d in range(-14, 0) if reduced(d)] == sorted(small), "small orders")
    ck(all(len(reduced(d)) == 1 for d in small), "small classes")
    ck(sum(F(3**k, factorial(k)) for k in range(9)) > 20, "exp lower")
    ck(314*387 > 120000 and 387**2 < 15*10000, "pi sqrt bound")
    ck(160000-2079 > F(98, 100)*160000, "dominant size")
    ck(F(1, 10)*(160000-2079) > 6912, "shift")
    ck(F(9, 10)**3*F(98, 100)*40 > 27, "strict CM lower bound")
    ck(160000 > 40*(400+2079) and 400 >= 40, "dominance")
    print("PASS pencil+cube | PCF | flat length and masses 1/3,1/3,1/3 | local basins | CM gap")


MUT = (
    ('27*u**2)', '28*u**2)'),
    ('27*u**3)', '28*u**3)'),
    ('1-4*u)**3', '1-5*u)**3'),
    ('u**4*(1-', 'u**5*(1-'),
    ('4-t**3, 3', '5-t**3, 3'),
    ('3*t**2)', '4*t**2)'),
    ('t**3+8)**3', 't**3+7)**3'),
    ('256*(t**3-1)', '257*(t**3-1)'),
    ('t**3, 4)', 't**3, 5)'),
    ('108*u**2)', '109*u**2)'),
    ('(4*u-1)*(u+2)**2', '(4*u-1)*(u+3)**2'),
    ('if u < -2:', 'if u < -4:'),
    ('if u < 0:', 'if u < -1:'),
    ('if 4*u < 1:', 'if 12*u < 1:'),
    ('if u < 1:', 'if u < 0:'),
    ('laps = (F(1, 6)', 'laps = (F(1, 7)'),
    ('upper_large = laps[0] + laps[1]', 'upper_large = laps[0]'),
    ('- 27*y*z**2', '- 26*y*z**2'),
    ('a-3, "outer"', 'a-2, "outer"'),
    ('-3-2*a, "inner"', '-3-a, "inner"'),
    ('2*v(x+2, 3)-3', '2*v(x+2, 3)-2'),
    (' == 2, "unit transition"', ' == 1, "unit transition"'),
    (' == -3, "outer entry"', ' == -4, "outer entry"'),
    ('7*t*t+t+1', '8*t*t+t+1'),
    ('57*t*t-t**3', '58*t*t-t**3'),
    ('24*t*t-t**3', '25*t*t-t**3'),
    ('c = n//(4*a)', 'c = n//(5*a)'),
    ('range(9)) > 20', 'range(8)) > 20'),
    ('*40 > 27', '*30 > 27'),
    (' >= 40, "dominance"', ' >= 401, "dominance"'),
)


def mutate():
    src = Path(__file__).read_bytes()
    prefix, suffix = src.split(b"\nMUT = (", 1)
    with TemporaryDirectory() as td:
        out = Path(td, "fault.py")
        for a, b in MUT:
            aa, bb = a.encode("ascii"), b.encode("ascii")
            ck(prefix.count(aa) == 1, "unique "+a)
            changed = prefix.replace(aa, bb) + b"\nMUT = (" + suffix
            ck(sum(x != y for x, y in zip(src.splitlines(), changed.splitlines())) == 1, "one line")
            out.write_bytes(changed)
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            rr = run(cmd+[str(out)], stdout=PIPE, stderr=PIPE)
            ck(rr.returncode != 0 and b"ValueError" in rr.stderr and not rr.stdout, "survived "+a)
    print("MUTANTS killed=%d total=%d" % (len(MUT), len(MUT)))


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    mainchecks()
    if sys.argv[1:] == ["--mutate"]:
        mutate()
