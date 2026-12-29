"""Independent exact algebra and finite-jet checks for the Mari threshold example."""
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


class Mismatch(Exception):
    pass


def eq(name, x, y):
    if x != y:
        raise Mismatch(name)


class P:
    """Sparse rational polynomial; monomials are sorted strings of one-letter variables."""
    def __init__(self, value):
        if isinstance(value, P):
            self.d = value.d
        elif isinstance(value, str):
            self.d = {value: F(1)}
        elif isinstance(value, dict):
            self.d = {k: v for k, v in value.items() if v}
        else:
            self.d = {"": F(value)} if value else {}

    def __add__(self, other):
        d = self.d.copy()
        for k, v in P(other).d.items():
            d[k] = d.get(k, 0) + v
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) + (-self)

    def __mul__(self, other):
        d = {}
        for k, v in self.d.items():
            for j, w in P(other).d.items():
                mon = "".join(sorted(k + j))
                d[mon] = d.get(mon, 0) + v * w
        return P(d)

    __rmul__ = __mul__

    def __pow__(self, k):
        ans = P(1)
        for _ in range(k):
            ans = ans * self
        return ans

    def __eq__(self, other):
        return self.d == P(other).d

    def dx(self, x):
        return P({k.replace(x, "", 1): v * k.count(x) for k, v in self.d.items() if x in k})

    def along(self, data):
        return sum((self.dx(var) * change for var, change in data.items()), P(0))


def syms(s):
    return tuple(P(c) for c in s)


def verify():
    r, f, p, w, t, u = syms("rfpwtu")
    d = 12 + r**2  # M01
    qn = 2 * r**2 - 72  # M02
    gn = P(4)  # M03
    # For v=r/D, v'=n/D^2, v''=(D*n'-2*n*D')/D^3.
    n = d - r * d.dx("r")  # M04
    vpp = d * n.dx("r") - 2 * n * d.dx("r")  # M05
    eq("vpp", vpp, qn * r)
    eq("convex", 2 * (d**2 + qn) - d**2, r**2 * (r**2 + 28))
    gap = gn * d - qn  # M06
    eq("radial bound", gap, 120 + 2 * r**2)
    gapd = gap - gn * d.dx("r")  # M07
    eq("tangential slack", gapd, 2 * (r - 2)**2 + 112)
    # Independent total derivative of T=p^2-1-(1+G)f^2 after clearing D^2.
    base = p**2 - 1 - f**2  # M08
    baseprime = base.along({"p": (d**2 + qn) * f, "f": p * d**2})
    num = -baseprime + 2 * f * p * gn * d - f**2 * gn * d.dx("r")  # M09
    eq("T derivative", num, f * ((2 * p - f) * gap + f * gapd))
    fourenergy = 4 * p**2 - f**2  # M10
    ep = fourenergy.along({"f": p * d**2, "p": (d**2 + qn) * f})
    eq("energy derivative", ep, 2 * p * f * (3 * d**2 + 4 * qn))
    # -Delta(w/f) in divergence form; t=w' and u=w''.
    flux = f * t - p * w  # M11
    dp = (d**2 + qn) * f  # M12
    deriv = flux.along({"f": d**2 * p, "t": d**2 * u, "p": dp, "w": d**2 * t})
    eq("Liouville", -deriv, f * (-d**2 * u + (d**2 + qn) * w))
    # Ground transform local product rule with one generic gradient component.
    e, de, y, dy = syms("abcy")
    phip = de * y + e * dy  # M13
    testp = de * y**2 + 2 * e * y * dy  # M14
    eq("ground transform", phip**2 - de * testp, e**2 * dy**2)
    # Riccati comparison s=b*(1+x)/(1-x), x=exp(-2*b*t).
    b, x, h, s = syms("bxhs")
    sn = b * (1 + x)  # M15
    sd = 1 - x  # M16
    xp = -2 * b * x  # M17
    residue_numerator = P({})
    for key, val in sn.d.items():
        residue_numerator += P(key.replace("x", "")) * val if key.replace("x", "") else P(val)
    eq("blow-up branch", residue_numerator, 2 * b)
    sder = (sn.dx("x") * sd - sn * sd.dx("x")) * xp
    eq("coth", sder + sn**2, b**2 * sd**2)
    eq("order integrating factor", h**2 - s**2, (h - s) * (h + s))
    eq("sqrt tail bound", b**2 - 1 - 2 * (b - 1), (b - 1)**2)
    # Arbitrary dimension, complex solutions handled by linearity.
    m, k, n, z, y, a = syms("mknzya")
    # n represents nu/f^2. y=z', a=z'', all algebraically independent.
    first = y - F(1, 2) * m * z  # M18
    second = a - m * y + F(1, 4) * m**2 * z  # M19
    lam = k**2 + F(1, 4) * m**2  # M20
    lhs = second + m * h * first + (lam - n) * z  # M21
    coeff = k**2 - F(1, 2) * m**2 * (h - 1) - n  # M22
    eq("projected oscillator", lhs, a + m * (h - 1) * y + coeff * z)
    # A^2=-k^2 I; oscillator group determinant checked modulo c^2+s^2=1.
    c, s = syms("cs")
    flow1 = k * c * z + s * y
    flow2 = -k * s * z + c * y
    wave = {"c": -k * s, "s": k * c}
    eq("fundamental top", flow1.along(wave), k * flow2)
    eq("fundamental bottom", flow2.along(wave), -k * flow1)
    ad = c**2 + s**2  # M23
    eq("oscillator determinant", ad - 1, c**2 - (1 - s**2))
    # w=e^(ikr)*eta; j is reciprocal dilation, y=eta', a=eta''.
    j = P("j")
    real1 = j * y  # M24
    imag1 = k * z  # M25
    derivs = {"z": j * y, "y": j * a}
    real2 = real1.along(derivs) - k * imag1  # M26
    imag2 = imag1.along(derivs) + k * real1  # M27
    eq("Weyl real", -real2 - k**2 * z, -j**2 * a)
    eq("Weyl imaginary", -imag2, -2 * k * j * y)
    jets()


def conv(a, b, k):
    return sum((a[j] * b[k - j] for j in range(k + 1)), F(0))


def jets():
    # Two independent solvers: a recurrence after multiplying by (12+r^2)^2,
    # and truncated Neumann iteration with a geometric expansion of D^-2.
    order = 53
    size = order + 1
    f = [F(0)] * size
    f[1] = F(1)  # M28
    # D^2 f''=(r^4+26 r^2+72) f.
    for k in range(order - 1):
        rf = 72 * f[k]  # M29
        if k >= 2:
            rf += 26 * f[k - 2] - 24 * k * (k - 1) * f[k]  # M30
        if k >= 4:
            rf += f[k - 4] - (k - 2) * (k - 3) * f[k - 2]  # M31
        f[k + 2] = F(rf, 144 * (k + 2) * (k + 1))  # M32
    coeff = [F(0)] * size
    inv = [F(0)] * size
    for j in range(size // 2):
        inv[2 * j] = F((-1)**j * (j + 1), 12**(j + 2))  # M33
    for k in range(size):
        coeff[k] = int(k == 0) - 72 * inv[k]  # M34
        if k >= 2:
            coeff[k] += 2 * inv[k - 2]  # M35
    term = [F(0)] * size
    term[1] = F(1)
    total = list(term)
    idx = 0
    while any(term):
        eq("Picard lowest monomial", next(k for k, x in enumerate(term) if x), 2 * idx + 1)
        step = [F(0)] * size
        for k in range(2 * idx + 1, order - 1, 2):
            step[k + 2] = F(conv(term, coeff, k), (k + 1) * (k + 2))  # M36
        term = step
        total = [x + y for x, y in zip(total, term)]
        idx += 1
    eq("two f solvers", total, f)
    v = [F(0)] * size
    for j in range(size // 2):
        v[2 * j + 1] = F((-1)**j, 12**(j + 1))  # M37
    # Smooth u from series quotient v/f. Test independent PDE (f^2 u')'+f^2 u=0.
    g, numer = f[1:], v[1:]
    u = [F(0)] * order
    for k in range(order):
        rem = sum((g[i] * u[k - i] for i in range(1, k + 1)), F(0))
        u[k] = F(numer[k] - rem, g[0])  # M38
    eq("u(0)", u[0], F(1, 12))
    eq("u quadratic", u[2], F(-1, 72))
    eq("even radial series", all(not x for x in u[1::2]), True)
    area = [conv(f, f, k) for k in range(order)]
    du = [(i + 1) * u[i + 1] for i in range(order - 1)]  # M39
    flux = [conv(area, du, k) for k in range(order - 1)]
    for k in range(order - 2):
        lhs = (k + 1) * flux[k + 1] + conv(area, u, k)  # M40
        eq("divergence PDE jet", lhs, 0)
    for k in range(order - 1):
        eq("v ODE jet", (k + 2) * (k + 1) * v[k + 2], conv(coeff, v, k) - v[k])


def modes():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutate():
    # Each entry edits one specific nonempty expression on a tagged line.
    # No mutation of expected answers, test-control statements or report strings.
    rules = [
        ("12 +", "13 +"), ("- 72", "- 70"), ("P(4)", "P(3)"), ("d - r", "d + r"),
        ("- 2 *", "- 3 *"), (" - qn", " + qn"), ("gap -", "gap +"), ("- f**2", "+ f**2"),
        ("- f**2", "+ f**2"), ("4 * p", "5 * p"), (" - p", " + p"), ("+ qn", "- qn"),
        (" + e", " - e"), ("+ 2 *", "+ 3 *"), ("1 + x", "1 - x"), ("1 - x", "2 - x"),
        ("-2 *", "-3 *"), ("F(1, 2)", "F(1, 3)"), ("a - m", "a + m"), ("F(1, 4)", "F(1, 5)"),
        ("+ m *", "- m *"), ("F(1, 2)", "F(1, 3)"), ("+ s**2", "- s**2"), ("j * y", "j * z"),
        ("k * z", "k * y"), (" - k", " + k"), (" + k", " - k"), ("F(1)", "F(2)"),
        ("72 *", "73 *"), ("26 *", "25 *"), ("(k - 3)", "(k - 1)"), ("144 *", "145 *"),
        ("(j + 1)", "(j + 2)"), ("- 72", "- 71"), ("+= 2", "+= 3"), ("(k + 1)", "(k + 2)"),
        ("12**", "11**"), (" - rem", " + rem"), ("i + 1) *", "i + 2) *"), (" + conv", " - conv"),
    ]
    src = Path(__file__).read_bytes()
    lines = src.decode("ascii").splitlines(keepends=True)
    eq("format LF", b"\r" not in src and src.endswith(b"\n"), True)
    opt = sys.flags.optimize
    flags = (["-B"] if sys.flags.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    if opt:
        flags.append("-" + "O" * opt)
    stamp = ",".join(map(str, map(int, modes())))
    env = dict(os.environ, REFEREE_EXPECT=stamp)
    with tempfile.TemporaryDirectory() as td:
        dst = Path(td).joinpath("referee_child.py")
        for i, (old, new) in enumerate(rules, 1):
            tag = "# M%02d" % i
            hits = [j for j, line in enumerate(lines) if line.rstrip().endswith(tag)]
            eq("unique line", len(hits), 1)
            j = hits[0]
            eq("unique replacement", lines[j].count(old), 1)
            copy = lines[:]
            copy[j] = lines[j].replace(old, new)
            data = "".join(copy).encode("ascii")
            compile(data, str(dst), "exec")
            dst.write_bytes(data)
            cp = subprocess.run([sys.executable] + flags + [str(dst), "--child"], capture_output=True, env=env)
            eq("mathematical exit " + tag, cp.returncode, 19)
            eq("child stderr " + tag, cp.stderr, b"")
            eq("math witness " + tag, cp.stdout.startswith(b"MISMATCH "), True)
            print(tag[2:] + " " + cp.stdout.decode("ascii").strip())
    print("physical_mutations_killed=%d" % len(rules))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--child"]:
        seen = ",".join(map(str, map(int, modes())))
        if seen != os.environ.get("REFEREE_EXPECT"):
            raise RuntimeError("child flags differ")
    elif sys.argv[1:] not in ([], ["--mutate"]):
        raise ValueError("unexpected mode")
    try:
        verify()
    except Mismatch as e:
        print("MISMATCH " + str(e))
        return 19
    print("PASS exact rational polynomial identities; degree 53 f/v, degree 52 u, radial PDE through degree 50")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
