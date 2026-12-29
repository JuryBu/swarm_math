"""Exact algebraic certificates for a three-dimensional threshold eigenfunction.

The analytic arguments (completeness, self-adjointness and Weyl sequences) are
in the accompanying manuscript. This program checks their algebraic inputs,
not an approximation to the solution of the metric ODE.
"""
import ast
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


class P:
    """Sparse integral polynomial: a commutative monomial is a sorted tuple."""
    def __init__(self, arg):
        if isinstance(arg, P):
            self.c = arg.c
        elif isinstance(arg, dict):
            self.c = {m: c for m, c in arg.items() if c}
        elif isinstance(arg, str):
            self.c = {(arg,): 1}
        else:
            self.c = {(): arg} if arg else {}

    def __add__(self, other):
        c = dict(self.c)
        for m, v in P(other).c.items():
            c[m] = c.get(m, 0) + v
        return P(c)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -v for m, v in self.c.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) - self

    def __mul__(self, other):
        c = {}
        for m, a in self.c.items():
            for n, b in P(other).c.items():
                k = tuple(sorted(m + n))
                c[k] = c.get(k, 0) + a * b
        return P(c)

    __rmul__ = __mul__

    def __pow__(self, n):
        t = P(1)
        for _ in range(n):
            t = t * self
        return t


def diff(poly, rules):
    out = P(0)
    for m, a in P(poly).c.items():
        for var in set(m) & set(rules):
            rest = list(m)
            rest.remove(var)
            out += P({tuple(rest): a * m.count(var)}) * rules[var]
    return out


def eq(a, b, label):
    if (P(a) - b).c:
        raise Failure(label)


def verify():
    x = P("r")
    dx = {"r": 1}
    D = 12 + x*x  # change:12|10
    Q = 2*x*x - 72  # change:72|70
    B = D**2 + Q  # change:+ Q|- Q
    vp = D - x*diff(D, dx)  # change:D -|D +
    vpp = D*diff(vp, dx) - 2*diff(D, dx)*vp  # change:2*diff|3*diff
    eq(vp, 12 - x*x, "Dirichlet numerator slope")
    eq(vpp, Q*x, "zero-energy equation")
    eq(B, x**4 + 26*x*x + 72, "positive curvature coefficient numerator")
    lower = 2*B - D**2  # change:2*B|3*B
    eq(lower, x*x*(x*x+28), "twice the lower curvature slack")
    excess = 4*D - Q  # change:4*D|3*D
    eq(excess, 120 + 2*x*x, "radial envelope gap")
    minus_gp = 4*diff(D, dx)  # change:4*diff|5*diff
    slack = 2*(x-2)**2 + 112  # change:112|110
    eq(excess-minus_gp, slack, "completed square for moving barrier")
    tail = 2*D**2 - x*x*Q  # change:2*D|3*D
    eq(tail, 120*x*x+288, "inverse-square leading coefficient")
    dist = D**2 - x**4  # change:- x**4|+ x**4
    eq(dist, 24*x*x+144, "tail bound for squared mass")
    near = D**2 - 144  # change:144|143
    eq(near, x*x*(24+x*x), "pole bound for squared mass")
    # D is positive; q=Q/D^2; b=B/D^2; G=4/D. No ODE sampling.
    f, p, h, j = map(P, ("f", "f1", "f2", "f3"))
    v, w, y = map(P, ("v", "v1", "v2"))
    rho, gp = P("G"), P("G1")
    jet = {"f": p, "f1": h, "f2": j, "v": w, "v1": y, "G": gp}
    boost = 4*p*p - f*f  # change:4*p|3*p
    eq(diff(boost, jet), 2*p*(4*h-f), "growth barrier derivative")
    C = p*p - 1 - (1+rho)*f*f  # change:1+rho|1-rho
    Cp = 2*p*(h-(1+rho)*f) - gp*f*f  # change:- gp|+ gp
    eq(diff(C, jet), Cp, "tangential sectional barrier derivative")
    eq(C+1+(1+rho)*f*f, p*p, "pole normalization")
    k = P("q")
    specialized = 2*f*p*(k-rho) - gp*f*f  # change:k-rho|k+rho
    eq(specialized, 2*p*((1+k)*f-(1+rho)*f)-gp*f*f, "metric ODE in barrier")
    barrier_gap = (2*p-f)*(rho-k) + f*(rho-k+gp)  # change:+gp|-gp
    eq(-specialized, f*barrier_gap, "positive-cone proof")
    ric_rad = -2*h*f  # change:-2*h|-3*h
    ric_tan = -h*f + 1 - p*p  # change:- p*p|+ p*p
    eq(ric_rad, -h*f-h*f, "sum of two radial sections, cleared")
    eq(ric_tan, (1-p*p)-f*h, "radial and tangential sections, cleared")
    rad_slack = 2*(1+rho)*f*f - 2*h*f  # change:2*h*f|3*h*f
    tan_slack = -C + (1+rho)*f*f - h*f  # change:-C|C
    eq(rad_slack, ric_rad+2*(1+rho)*f*f, "all radial unit directions")
    eq(tan_slack, ric_tan+2*(1+rho)*f*f, "all tangential unit directions")
    u1 = f*w-v*p  # change:-v*p|+v*p
    u2 = f*diff(u1, jet) - 2*p*u1  # change:2*p*u1|3*p*u1
    eq(u1, f*w-p*v, "first quotient derivative, cleared")
    eq(u2, f*f*y-2*f*p*w-f*h*v+2*p*p*v, "second quotient derivative, cleared")
    lap = u2 + 2*p*u1  # change:2*p*u1|p*u1
    eq(lap, f*f*y-f*h*v, "spherical radial divergence")
    eigen = f*f*(k*v)-f*((1+k)*f)*v  # change:1+k|2+k
    eq(eigen, -f*f*v, "eigen-equation after both ODE substitutions")
    u, up, z, zp = map(P, ("u", "up", "z", "zp"))
    dtest = up*z + u*zp  # change:+ u*zp|- u*zp
    form = dtest**2 - u*u*zp*zp  # change:- u*u|+ u*u
    weak = up*(up*z*z+2*u*z*zp)  # change:2*u*z|3*u*z
    eq(form, weak, "ground-state transform")
    m, drift, ell, freq = map(P, ("m", "drift", "ell", "freq"))
    a0, a1, a2 = map(P, ("a0", "a1", "a2"))
    # Four times the conjugated separated equation (drift = f'/f - 1).
    first = 2*a1-m*a0  # change:-m*a0|+m*a0
    second = 4*a2-4*m*a1+m*m*a0  # change:4*m*a1|3*m*a1
    threshold = m*m + 4*freq*freq  # change:4*freq|3*freq
    ang = 4*ell*a0  # change:4*ell|3*ell
    osc = second+2*m*(1+drift)*first+threshold*a0-ang  # change:1+drift|1-drift
    target = 4*a2 + 4*m*drift*a1 + (4*freq*freq-2*m*m*drift-4*ell)*a0  # change:2*m*m|3*m*m
    eq(osc, target, "short-range oscillator equation")
    L, J = P("Linv"), P("ik")
    packet1 = L*a1+J*a0  # change:+J*a0|-J*a0
    packet2 = L*L*a2+2*J*L*a1+J*J*a0  # change:2*J|3*J
    wave_jet = {"a0": L*a1, "a1": L*a2}
    eq(diff(a0, wave_jet)+J*a0, packet1, "modulated cutoff first derivative")
    eq(diff(packet1, wave_jet)+J*packet1, packet2, "modulated cutoff second derivative")
    resid = -packet2 + J*J*a0 + k*a0  # change:+ k*a0|- k*a0
    eq(resid, -L*L*a2-2*J*L*a1+k*a0, "Weyl packet residual")
    # Spectrum is not inferred from these finite operations.
    return "PASS: exact polynomial certificates (geometry, threshold, radial bulk)"


def mutate():
    source = Path(__file__).read_bytes()
    decoded = source.decode("ascii")
    lines = decoded.splitlines(keepends=True)
    sep = "  # " + "change:"
    count = 0
    if b"\r" in source or any(len(x.rstrip("\n")) > 115 for x in lines):
        raise ValueError("source format")
    for node in ast.walk(ast.parse(decoded)):
        if isinstance(node, (ast.Assert, ast.Div)):
            raise ValueError("unexpected syntax")
    with tempfile.TemporaryDirectory() as tmp:
        for index, line in enumerate(lines):
            if sep not in line:
                continue
            left, note = line.split(sep)
            before, after = note.strip().split("|")
            if left.count(before) != 1:
                raise ValueError("ambiguous replacement: " + note)
            mutant = list(lines)
            mutant[index] = left.replace(before, after) + sep + note
            path = Path(tmp, "case_" + str(index) + ".py")
            path.write_bytes("".join(mutant).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run([sys.executable, *flags, str(path)], capture_output=True, check=False)
            if run.returncode != 41 or not run.stdout.startswith(b"MATH FAIL:") or run.stderr:
                raise ValueError("survived or nonmathematical failure: " + str(index+1))
            count += 1
    if count < 35:
        raise ValueError("insufficient physical cases")
    return "PASS: " + str(count) + "/" + str(count) + " physical single-line mathematical mutants killed"


if __name__ == "__main__":
    try:
        print(verify())
        if sys.argv[1:] == ["--mutate"]:
            print(mutate())
        elif sys.argv[1:]:
            raise ValueError("usage: [--mutate]")
    except Failure as reason:
        print("MATH FAIL:", reason)
        sys.exit(41)
