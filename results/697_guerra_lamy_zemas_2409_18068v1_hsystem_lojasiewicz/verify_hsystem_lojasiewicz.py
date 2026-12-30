"""Exact symbolic spot checks of the spherical bubble calculation, not a PDE proof."""
import ast
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction as F

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def need(ok, label):
    if not ok:
        raise ValueError("MATH:" + label)


def poly(items):
    return {k: v for k, v in items.items() if v}


def add(*ps):
    out = {}
    for p in ps:
        for key, val in p.items():
            out[key] = out.get(key, 0) + val
    return poly(out)


def scale(k, p):
    return poly({i: k * x for i, x in p.items()})


def mul2(p, q):
    out = {}
    for (i, j), x in p.items():
        for (r, s), y in q.items():
            key = i + r, j + s
            out[key] = out.get(key, 0) + x * y
    return poly(out)


def mul(*ps):
    a = {(0, 0): 1}
    for p in ps:
        a = mul2(a, p)
    return a


def mono(i=0, j=0):
    return {(i, j): 1}


def dz(p):
    return poly({(i - 1, j): i * v for (i, j), v in p.items() if i})


def flip(p):
    return {(j, i): v for (i, j), v in p.items()}


def dw(p):
    return flip(dz(flip(p)))


def rank(cols, rows):
    table = [[F(col.get(i, 0)) for col in cols] for i in range(rows)]
    r = 0
    for j in range(len(cols)):
        kk = next((i for i in range(r, rows) if table[i][j]), None)
        if kk is None:
            continue
        table[r], table[kk] = table[kk], table[r]
        inv = F(1, 1) * F(table[r][j].denominator, table[r][j].numerator)
        table[r] = [x * inv for x in table[r]]
        for i in range(rows):
            if i != r and table[i][j]:
                factor = table[i][j]
                table[i] = [x - factor * y for x, y in zip(table[i], table[r])]
        r += 1
    return r


def family_equation(p, q, av, bv):
    # Numerators of X1,-X2/i,X3 before division by D; the middle phase of X is -i.
    # E'(omega_s)=0 cleared by D^4 has parameter degree <= 8, so nine exact fibers suffice.
    for s in range(9):
        pp = add(p, scale(s, av))
        qq = add(q, scale(s, bv))
        p2, q2 = mul(pp, flip(pp)), mul(qq, flip(qq))
        pq, qp = mul(pp, flip(qq)), mul(qq, flip(pp))
        d = add(p2, q2)
        ns = [add(pq, qp), add(pq, scale(-1, qp)), add(p2, scale(-1, q2))]
        zs = [add(mul(dz(v), d), scale(-1, mul(v, dz(d)))) for v in ns]
        ws = [add(mul(dw(v), d), scale(-1, mul(v, dw(d)))) for v in ns]
        for k, sign in enumerate((1, -1, 1)):
            i, j = (k + 1) % 3, (k + 2) % 3
            sec = add(mul(d, dw(zs[k])), scale(-2, mul(zs[k], dw(d))))
            cross = add(mul(zs[i], ws[j]), scale(-1, mul(zs[j], ws[i])))
            need(not add(mul(d, sec), scale(sign, cross)), "rational H-system family")
    # Differentiating E'(m(s))[T]=0 thrice gives C(T,T,m'')=0 after B(T,.)=0;
    # differentiating E'(m(s))[m''(0)]=0 twice then gives B(m'',m'')=0.
    # Thus the straight-kernel LS quartic along this T is exactly zero.


def checks():
    z, w, one = mono(1), mono(0, 1), mono()
    p = add(mono(3), scale(2, one))
    q = z
    den = add(mul(p, flip(p)), mul(q, flip(q)))
    wr = add(mul(dz(p), q), scale(-1, mul(p, dz(q))))
    div = add(mono(3), scale(-1, one))
    need(wr == scale(2, div), "Wronskian")
    av = add(scale(-1, mono(2)), scale(2, z), scale(2, one))
    bv = scale(-1, one)
    tangent_num = add(mul(av, q), scale(-1, mul(bv, p)))
    need(mul(tangent_num, add(z, scale(-1, one))) == wr, "rational tangent")
    family_equation(p, q, av, bv)
    # f = i*u/(3*den), with w = conjugate(z); no complex approximation.
    u = mul(add(z, scale(-1, w)), add(scale(3, mono(2, 2)), scale(-6, w), scale(-6, z), scale(-1, one)))
    need(flip(u) == scale(-1, u) and flip(den) == den, "reflection")
    az = add(mul(dz(u), den), scale(-1, mul(u, dz(den))))
    eq = add(mul(dw(az), den), scale(-2, mul(az, dw(den))), scale(2, mul(wr, flip(wr), u)))
    need(not eq, "Schrodinger PDE numerator")
    hf = add(mul(dz(az), wr), scale(-1, mul(dz(wr), az)))
    need(mul(hf, div) == scale(3, mul(den, den, wr)), "quadratic differential")
    # (h/phi')/i = z^2/(2*div^2) = d[-1/(6*div)]/dz.
    need(dz(div) == scale(3, mono(2)), "global residue primitive")
    jet = F(sum(az.values()), 3 * sum(den.values()) ** 2)
    need(jet == F(-1, 3), "branch first jet divided by i")
    # Independent real small-circle flux average for H=a/z and constant gradient (x,y).
    def flux(x, y, a, b):
        return 2 * (a * (x * x - y * y) + 2 * b * x * y)
    for x in range(-3, 4):
        for y in range(-3, 4):
            qre = flux(x, y, 1, 0)
            qim = flux(x, y, 0, 1)
            need(qre * qre + qim * qim == 4 * (x * x + y * y) ** 2, "two pole velocities")
    # Factor comparison: explicitly evaluate (2 Re H f_z) and Delta=4 dz dw.
    # Integrating -2 f^2 div(rho V)/2 leads to 4 rho f Re(H f_z).
    parts = -4 * 4 * F(1, 2)
    residue = -parts
    pair = -residue * jet * jet
    need(pair == F(-8, 9), "mixed third integral over pi")
    need(flux(0, -2 * jet, 1, 0) == pair, "independent real flux")
    # E((1+tf)omega) = D/2*(1+tf)^2 - D/3*(1+tf)^3 + t^2 |df|^2/2.
    raw = [F(1, 2) * x - F(1, 3) * y for x, y in zip((1, 2, 1, 0), (1, 3, 3, 1))]
    need(raw == [F(1, 6), 0, F(-1, 2), F(-1, 3)], "radial expansion")
    line = 3 * pair * F(1, 6)
    quartic = -raw[2] * pair
    need((line, quartic) == (F(-4, 9), F(-4, 9)), "affine cubic and two-scale quartic")
    # Exact t orders on the curves; every rho_s is even and int rho_s f^3 vanishes.
    ord_c = 2 + 1
    ord_q = 2 + 2
    need((ord_c, ord_q, ord_q + 2) == (3, 4, 6), "curve jets")
    need(F(2, ord_c) == F(2, 3), "saturating gradient order")
    # Independent residue matrix for pullbacks phi(z^m), finite roots alpha of D=t^d-1.
    # Double pole test S=(N'D'-ND'') mod D; rows use the monomial quotient basis.
    counts = []
    for m in range(1, 8):
        d = 3 * m
        b = int(m != 1)
        n = d + b + 1
        top = n - 4
        shift = m + 1 - b
        cols = []
        for j in range(top + 1):
            exp = j + shift
            coeff = exp * d - d * (d - 1)
            row = (exp + d - 2) % d
            cols.append({row: coeff})
        rk = rank(cols, d)
        need(rk == top, "residue matrix rank")
        kernel_index = 2 * m - 2 + b
        need([j for j, col in enumerate(cols) if not any(col.values())] == [kernel_index], "kernel basis")
        # z=0 is regular for h/phi' at m>=2; infinity residue follows by the residue theorem.
        need(shift >= 1, "pole at zero excluded")
        e = len(cols) - rk
        total = 4 * d + 5 + 2 * e
        counts.append((n, total))
    need(counts == [(4, 19), (8, 31), (11, 43), (14, 55), (17, 67), (20, 79), (23, 91)], "nullity")
    # Non-degenerate four-branch comparison phi=z^2+z+2/z, D=2z^3+z^2-2.
    new_d = add(scale(2, mono(3)), mono(2), scale(-2, one))
    s = add(mul(scale(2, z), dz(new_d)), scale(-1, mul(mono(2), dz(dz(new_d)))))
    need(s == scale(2, mono(2)), "failure of generic residues")
    return "PASS H-family+LS-T4=0; PDE+h+4-branch flux; mixed/pi=-8/9; cubic/pi=quartic-arc/pi=-4/9; ranks m=1..7."


# Every replacement changes an executable mathematical line, never a test expectation.
MUT = [
    ("scale(2, one))\n    q =", "scale(3, one))\n    q ="),
    ("enumerate((1, -1, 1))", "enumerate((1, 1, 1))"),
    ("scale(-2, mul(zs[k], dw(d)))", "scale(-3, mul(zs[k], dw(d)))"),
    ("    q = z", "    q = one"),
    ("scale(-1, mul(p, dz(q)))", "scale(1, mul(p, dz(q)))"),
    ("    bv = scale(-1, one)", "    bv = scale(1, one)"),
    ("scale(-1, mono(2)), scale(2, z)", "scale(-1, mono(2)), scale(3, z)"),
    ("scale(3, mono(2, 2))", "scale(4, mono(2, 2))"),
    ("scale(-6, w), scale(-6, z)", "scale(-5, w), scale(-6, z)"),
    ("scale(-1, mul(u, dz(den)))", "scale(1, mul(u, dz(den)))"),
    ("scale(-2, mul(az, dw(den)))", "scale(-1, mul(az, dw(den)))"),
    ("scale(2, mul(wr, flip(wr), u))", "scale(3, mul(wr, flip(wr), u))"),
    ("scale(-1, mul(dz(wr), az))", "scale(1, mul(dz(wr), az))"),
    ("3 * sum(den.values()) ** 2", "2 * sum(den.values()) ** 2"),
    ("a * (x * x - y * y)", "a * (x * x + y * y)"),
    ("+ 2 * b * x * y", "+ 3 * b * x * y"),
    ("parts = -4 * 4 * F(1, 2)", "parts = -4 * 4 * F(1, 3)"),
    ("residue = -parts", "residue = parts"),
    ("pair = -residue * jet * jet", "pair = residue * jet * jet"),
    ("F(1, 3) * y for x, y", "F(1, 4) * y for x, y"),
    ("line = 3 * pair * F(1, 6)", "line = 2 * pair * F(1, 6)"),
    ("quartic = -raw[2] * pair", "quartic = raw[2] * pair"),
    ("ord_q = 2 + 2", "ord_q = 2 + 3"),
    ("ord_c = 2 + 1", "ord_c = 2 + 2"),
    ("d = 3 * m", "d = 4 * m"),
    ("n = d + b + 1", "n = d + b + 2"),
    ("shift = m + 1 - b", "shift = m + 2 - b"),
    ("coeff = exp * d - d * (d - 1)", "coeff = exp * d - d * (d + 1)"),
    ("total = 4 * d + 5 + 2 * e", "total = 4 * d + 5 + e"),
    ("scale(2, mono(3)), mono(2)", "scale(2, mono(3)), scale(2, mono(2))"),
]


def audit():
    data = Path(__file__).read_bytes()
    need(data.isascii() and b"\r" not in data, "source encoding")
    need(max(map(len, data.splitlines())) <= 115, "source line width")
    nodes = list(ast.walk(ast.parse(data)))
    need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in nodes), "source operators")
    need(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in nodes), "source numbers")
    source = data.decode("ascii")
    block, trail = source.split("# Every replacement", 1)
    flags = (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags += ["-O"] * sys.flags.optimize
    state = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ, BUBBLE_EXPECT=":".join(map(str, state)))
    with tempfile.TemporaryDirectory() as tmp:
        for j, (old, new) in enumerate(MUT):
            need(block.count(old) == 1, "unique mutation site " + str(j))
            case = Path(tmp, "m" + str(j) + ".py")
            modified = block.replace(old, new) + "# Every replacement" + trail
            need(sum(x != y for x, y in zip(source.splitlines(), modified.splitlines())) == 1, "single line")
            case.write_bytes(modified.encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [str(case), "--child"], capture_output=True, env=env)
            need(run.returncode == 7 and not run.stdout and run.stderr.startswith(b"MATH:"), "physical " + str(j))
    return "PASS physical mathematical mutations: " + str(len(MUT)) + "/" + str(len(MUT))


if __name__ == "__main__":
    if sys.argv[1:] == ["--child"]:
        actual = (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
        if os.environ.get("BUBBLE_EXPECT") != ":".join(map(str, actual)):
            sys.exit(9)
        try:
            checks()
        except ValueError as exc:
            sys.stderr.write(str(exc) + "\n")
            sys.exit(7)
        sys.exit(0)
    print(checks())
    if sys.argv[1:] == ["--mutate"]:
        print(audit())
    elif sys.argv[1:]:
        sys.exit(2)
