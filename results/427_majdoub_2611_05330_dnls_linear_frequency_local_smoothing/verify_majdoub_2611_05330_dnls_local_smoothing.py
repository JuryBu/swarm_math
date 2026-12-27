from __future__ import annotations

import ast
import hashlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def small_atan(x):
    need(0 <= x <= Q(1, 2), "alternating interval domain")
    v = sum(Q((-1) ** j * x ** (2 * j + 1), 2 * j + 1) for j in range(20))
    return v, v + Q(x ** 41, 41)


def pi_pair():
    a, b = small_atan(Q(1, 5))
    c, d = small_atan(Q(1, 239))
    return 16 * a - 4 * d, 16 * b - 4 * c  # M01


def atan_pair(x, pi):
    if x < 0:
        l, h = atan_pair(-x, pi)
        return -h, -l
    if x > 1:
        l, h = atan_pair(Q(1, x), pi)
        return Q(pi[0], 2) - h, Q(pi[1], 2) - l
    if x > Q(1, 2):
        l, h = small_atan(Q(1 - x, 1 + x))
        return Q(pi[0], 4) - h, Q(pi[1], 4) - l
    return small_atan(x)


def tan_add(x, y):
    return Q(x + y, 1 - x * y)  # M02


def sn2(t):
    return Q(2 * t, 1 + t * t)  # M03


def cs2(t):
    return Q(1 - t * t, 1 + t * t)  # M04


def dens_y(t, y):
    return Q(4 * t, 1 + t * t * y * y)  # M05


def speed(b, lam):
    return -2 * lam * b  # M06


def orbit_weight_power(k, x):
    return Q(x * x, 4 * k * k + x * x)  # M07


def flat(s, k):
    return s * k  # M08


def clamped(s, k):
    return max(1, flat(s, k))  # M09


def quadratic_integrand(nu, x):
    return Q(2 * x * x, 4 * nu * nu + x * x)  # M10


def bprime(x):
    return Q(1, 4 + x * x)  # M11


def rho_window(r, mass):
    return r * mass * (1 + mass)  # M12


def time_cost(interval, mass):
    return interval * mass  # M13


def scaling_cost(r, t, mass):
    return Q(rho_window(r, mass) + time_cost(2 * r * r * t, mass), r)  # M14


def norm_dilation(lam, e):
    return lam * e  # M15


def passage(lam, b, energy, weight2):
    return Q(norm_dilation(lam, energy) * weight2, abs(speed(b, lam)))  # M16


def residence(lam, b, mass, w):
    return Q(w * mass, 2 * lam * b)  # M17


def mass_angle_pi(angles, rad):
    return 4 * sum(angles) + rad  # M18


def gap_pi(m):
    return Q(2 - m, 4)  # M19


def pole_speed(real):
    return -4 * real  # M20


def sob_shift(eta, alpha):
    return abs(eta + alpha)  # M21


def sech_even(n):
    if n == 2:
        return Q(2)
    return Q(n - 2, n - 1) * sech_even(n - 2)  # M22


def kato_free_real(fplus, fminus):
    return Q((fplus + fminus) ** 2, 2)  # M23


def normalized_slab(r, t):
    return 2 * r * r * t  # M24


def b_deriv_parameter(nu, x):
    return -Q(x, 4 * nu * nu + x * x)  # M25



def product(z, w):
    return z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]


def addpairs(terms):
    terms = list(terms)
    return sum(z[0] for z in terms), sum(z[1] for z in terms)


def n2(z):
    return z[0] * z[0] + z[1] * z[1]


def translate_plancherel():
    # Four translations separate the four input frequencies exactly. No frequency alias in x.
    eta_grid = [-1, 0, 1, 2]
    coeff = {-1: (2, 1), 0: (3, -1), 1: (-1, 4), 2: (1, 2)}
    w = {-1: (1, 2), 0: (4, 0), 1: (1, -2)}
    root = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    # This algebraic identity is independent of the choice of bounded multiplier.
    b = lambda x: Q(x, 1 + abs(x))
    for xi in range(-2, 4):
        mix = [(eta, product(w.get(xi - eta, (0, 0)), coeff[eta])) for eta in eta_grid]
        for mode in range(2):
            # mode 0: Fourier action of d[W_z,A]; mode 1: applying D after the window.
            diag = lambda eta: xi * (b(eta) - b(xi)) if mode == 0 else 1
            lhs = 0
            for z in range(4):
                amps = (product(c, root[((eta - xi) * z) % 4]) for eta, c in mix)
                val = addpairs((diag(eta)*c[0], diag(eta)*c[1]) for eta, c in zip(eta_grid, amps))
                lhs += n2(val)
            rhs = sum(n2(c) * diag(eta) ** 2 for eta, c in mix)
            need(lhs == 4 * rhs, "translated Fourier orthogonality")
    # Finite convolution analog of the identical center weights on both sides of absorption.
    a, kernel, energies = [2, 3, 7, 11, 1], [1, 4, 6, 4, 1], [11, 0, 5, 1, 2]
    broad = [sum(a[h] * kernel[(h-z) % 5] for h in range(5)) for z in range(5)]
    lhs = sum(g*f for g, f in zip(broad, energies))
    rhs = sum(a[h] * sum(kernel[(h-z) % 5]*energies[z] for z in range(5)) for h in range(5))
    need(lhs == rhs and sum(broad) == sum(kernel) * sum(a), "same convolution")


def cases():
    translate_plancherel()
    pi = pi_pair()
    need(Q(314159265358979323846, 10 ** 20) < pi[0] < pi[1] < Q(314159265358979323847, 10 ** 20), "pi")
    one = tan_add(Q(1, 5), Q(1, 5))
    two = tan_add(one, one)
    need(tan_add(two, -Q(1, 239)) == 1, "Machin tangent")
    count = 0
    for t in [Q(1, 31), Q(1, 3), Q(3, 5), Q(15, 16), Q(1)]:
        s, c = sn2(t), cs2(t)
        need(s == Q(2, Q(1, t) + t) and c == 1 - t * s, "double angles")
        need(s * s + c * c == 1, "unit circle")
        for y in [Q(-8, 9), Q(-1, 4), Q(0), Q(5, 7), Q(8, 9)]:
            ch = Q(1 + y * y, 1 - y * y)
            need(Q(4 * s, (ch + c) * (1 - y * y)) == dens_y(t, y), "mass change")
            need(dens_y(t, y) == Q(4 * t, 1 + (t * y) ** 2), "primitive derivative")
            count += 1
        if t < 1:
            b = Q(c, s)
            need(Q(1, b) == tan_add(t, t), "velocity to mass-angle")
        lo, hi = atan_pair(t, pi)
        need(0 < 8 * lo <= 8 * hi <= 2 * pi[1], "substationary mass")
    z = [Q(-19), Q(-3, 2), Q(-1), Q(-1, 7), Q(0), Q(1, 5), Q(1), Q(7, 3), Q(31)]
    for x in z:
        lo, hi = atan_pair(Q(abs(x), 2), pi)
        need(hi - lo < Q(1, 10 ** 12), "angle precision")
        need(abs(x) * (Q(pi[1], 2) - lo) <= 2, "bounded symbol deficit")
        need(bprime(x) * (4 + x * x) == 1, "symbol derivative")
        for nu in [1, 2, Q(17, 5), 81]:
            jac = -Q(x, 4 * nu ** 2) * Q(1, 1 + Q(x, 2 * nu) ** 2)
            need(jac == b_deriv_parameter(nu, x), "spectral antiderivative")
            need(quadratic_integrand(nu, x) == -2 * x * jac, "quadratic coefficient")
        a, b = atan_pair(Q(x, 2), pi)
        for y in z:
            c, d = atan_pair(Q(y, 2), pi)
            if x != y:
                need(abs(x) * max(abs(a - d), abs(b - c)) <= 2 * pi[0] * abs(x - y), "commutator")
            count += 1
    for scale in [Q(1, 101), Q(1, 2), Q(1), Q(15, 7), Q(64), Q(65536)]:
        for k0 in [Q(0), Q(2, 7), Q(91)]:
            need(flat(scale, k0) == k0 * scale, "flat scale")
            need(clamped(scale, k0) == (1 if scale * k0 < 1 else scale * k0), "clamped scale")
        for k in [Q(1, 5), Q(1), Q(7)]:
            for x in [Q(-6), Q(0), Q(17, 3)]:
                need(orbit_weight_power(k, scale * x) == Q(x*x, 4*(Q(k, scale))**2+x*x), "orbital weight")
            mass = Q(3, 5)
            need(norm_dilation(scale, k) == scale * k, "homogeneous square")
            need(speed(k, scale) == -scale * (k + k), "signed velocity")
            need(passage(scale, k, mass, 7) == Q(7 * mass, 2 * k), "derivative before window")
            need(residence(scale, k, mass, 7) * scale == Q(7 * mass, 2 * k), "product mass obstruction")
            count += 1
    for r in [1, 2, 37, 10000]:
        for t in [Q(1, 31), Q(1), Q(21, 5)]:
            m = Q(11, 7)
            need(rho_window(r, m) == r * (m + m * m), "two endpoints")
            need(time_cost(t, m) == t * m, "averaged error")
            need(normalized_slab(r, t) == r ** 2 * (t + t), "time dilation")
            need(scaling_cost(r, t, m) == m * (1 + m + 2 * r * t), "sharp rescaling")
            count += 1
    for angles in [[Q(1, 12)], [Q(1, 8), Q(1, 12)], [Q(1, 1000)] * 73]:
        for rad in [Q(0), Q(1, 13)]:
            m = mass_angle_pi(angles, rad)
            need(m == sum(a + a + a + a for a in angles) + rad, "trace")
            need(m < 2 and gap_pi(m) == Q(1, 2) - Q(m, 4), "sector gap")
            need(all(a <= Q(1, 2) - gap_pi(m) for a in angles), "angle budget")
    for n in range(1, 15):
        need(mass_angle_pi([Q(1, 2)] * n, 0) == 2 * n, "rest cluster mass")
        need(pole_speed(Q(n, 13)) == -Q(n, 13) * 4, "soliton cone velocity")
    need(99 * sech_even(12) == Q(512, 7), "window mass")
    need(sob_shift(-3, 4) == 1 and sob_shift(3, 4) == 7, "localized frequency convolution")
    need(kato_free_real(3, 0) == Q(9, 2) and kato_free_real(3, -3) == 0, "free branches")
    return count


# Physical single-formula changes; the tests above are not modified.
MUT = [
    ("M01", "16 * a", "15 * a"), ("M02", "1 - x * y", "1 + x * y"),
    ("M03", "2 * t", "3 * t"), ("M04", "1 - t * t", "1 + t * t"),
    ("M05", "4 * t", "2 * t"), ("M06", "-2 * lam", "2 * lam"),
    ("M07", "4 * k * k", "k * k"), ("M08", "s * k", "s + k"),
    ("M09", "max(1,", "min(1,"), ("M10", "2 * x * x", "x * x"),
    ("M11", "4 + x * x", "2 + x * x"), ("M12", "1 + mass", "2 + mass"),
    ("M13", "interval * mass", "2 * interval * mass"), ("M14", ", r)", ", r * r)"),
    ("M15", "lam * e", "lam * lam * e"), ("M16", "abs(speed", "2 * abs(speed"),
    ("M17", "2 * lam * b", "2 * b"), ("M18", "4 * sum", "8 * sum"),
    ("M19", "2 - m", "2 + m"), ("M20", "-4 * real", "-2 * real"),
    ("M21", "eta + alpha", "eta - alpha"), ("M22", "n - 2, n - 1", "n - 1, n - 2"),
    ("M23", "** 2, 2", "** 2, 4"), ("M24", "2 * r * r * t", "2 * r * t"),
    ("M25", "-Q(x", "Q(x"),
]


def audit_source(raw):
    need(not any(c > 127 for c in raw) and b"\r" not in raw and raw.endswith(b"\n"), "source bytes")
    need(raw.splitlines()[0] == b"from __future__ import annotations", "first line")
    need(max(map(len, raw.splitlines())) <= 115, "line width")
    for n in ast.walk(ast.parse(raw.decode("ascii"), feature_version=(3, 9))):
        need(not isinstance(n, (ast.Div, ast.Assert)), "syntax gate")
        kinds = (int, str, bytes, bool, type(None))
        need(not isinstance(n, ast.Constant) or type(n.value) in kinds, "numeric gate")


def main():
    rows = cases()
    if sys.argv[1:] == ["--child"]:
        return
    raw = Path(__file__).read_bytes()
    audit_source(raw)
    lines = raw.decode("ascii").splitlines(keepends=True)
    checks = []
    with tempfile.TemporaryDirectory() as d:
        for tag, old, bad in MUT:
            where = [i for i, line in enumerate(lines) if line.rstrip().endswith("# " + tag)]
            need(len(where) == 1 and lines[where[0]].count(old) == 1, "mutation anchor")
            copy = lines[:]
            copy[where[0]] = copy[where[0]].replace(old, bad)
            file = Path(d).joinpath(tag + ".py")
            file.write_bytes("".join(copy).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run(cmd + [str(file), "--child"], capture_output=True, timeout=30)
            need(p.returncode != 0 and b"ArithmeticError:" in p.stderr and b"SyntaxError" not in p.stderr, tag)
            checks.append(tag)
    print("exact DNLS identities: PASS; grid cases:", rows)
    print("physical mutations killed:", len(checks), "survivors: 0")
    print("mutation ID digest:", hashlib.sha256(",".join(checks).encode("ascii")).hexdigest())
    print("No numerical PDE, spectral inversion, or formal proof is asserted.")


if __name__ == "__main__":
    main()
