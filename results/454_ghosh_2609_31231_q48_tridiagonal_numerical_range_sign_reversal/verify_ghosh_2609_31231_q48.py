"""Exact identity and counterexample certificates. Default: verify and run physical mutants."""
import ast
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


class Failed(Exception):
    pass


def ck(ok, tag):
    if not ok:
        raise Failed(tag)


def source_v(a, s, r):
    y = a*a
    v = [0] * 20
    v[19] = 2*s**5  # @M01
    v[18] = s**2 - 3*s**4  # @M02
    v[17] = 2*s**3 - 2*s**5  # @M03
    v[16] = 2*s**4 - 2*s**2
    v[15] = 4*s**3 - 2*s**5
    v[13] = -2*y*s**3 - 8*s**3 + 2*s**5 + 2*s  # @M04
    v[12] = -2*y*s**4
    v[11] = 2*y*s + 4*s**3 - 2*s
    v[10] = 2*s**2 + 4*y*s**4 - 4*y*s**2 - 2*s**4
    v[9] = 8*y*s**3 - 2*s - 4*y*s + 2*s**3
    v[8] = -2*y*s**4 - 2*y - 2*s**2
    v[7] = 8*y*s + 2*s - 4*y*s**3
    v[6] = 2*y*y*s**2 - 4*y*s**2 + 4*y
    v[5] = 2*y*s**3 + 4*y*y*s
    v[4] = -2*y - 4*y*y*s**2
    v[3] = -2*y*s - 4*y*y*s
    v[2] = -4*y*y
    v[1] = 4*y*y*s
    v[0] = 2*y*y  # @M05
    acc = 0
    for c in reversed(v):
        acc = acc*r + c
    return acc


def printed(a, s, r):
    y = a*a
    b1 = 4*y + s*s*r**8 + r**6 + r*r + s*s*r**4  # @M06
    b2 = 2*a*r*(s*r**3 + 1 + s*r + r*r)  # @M07
    b3 = (4*y*y + (1+6*y*s*s-4*y)*r**4 + (s**4-2+2*y*s*s)*r**8  # @M08
          + (1-2*s**4)*r**12 + s**4*r**16 + 4*y*s*r**3 + 4*y*s*r**7
          + 2*s*s*r**14 + 2*y*r*r + (6*y-4*y*s*s+2*s*s)*r**6)
    b4 = 4*a*r*r*(s**3*r**10 + (s-s**3)*r**8 + s*s*r**9  # @M09
                  + (-s+s**3)*r**4 + (1-s*s)*r**7 + (-s**3+s)*r**6
                  + (2*y+1)*r + (-1+s*s)*r**3 + 2*y*s + s*r*r + (s*s-1)*r**5)
    b5 = 2*y*r*r*(s*s*r**6 + 2*s*r**5 - 2*s*s*r**4 + r**4  # @M10
                  + s*s*r*r - 2*r*r + 2*s*r + 1)
    return b1, b2, b3, b4, b5


def pencil(a, s, r, x):
    z = (r, s*r*r, r**3, s*r**4)  # @M11
    u, v, w, t = [a*a + b*b + 2*a*b*x for b in z]  # @M12
    p = u+v+w+t
    q = u*w + u*t + v*t  # @M13
    d = (u+v-w-t)**2 + 4*v*w  # @M14
    ck(d == p*p-4*q, "GRAM")
    return p, q, d


def identities():
    # Degree ceilings (a,s,r)=(6,6,24); dependence on x is at most quadratic.
    for a in range(7):
        for s in range(7):
            for r in range(-12, 13):
                b1, b2, b3, b4, b5 = printed(a, s, r)
                for x in (-1, 0, 1):
                    p, q, d = pencil(a, s, r, x)
                    ck(p == b1+b2*x, "TRACE")
                    ck(d == b3+b4*x+b5*(2*x*x-1), "DISCRIMINANT")  # @M15
                    ck(q >= 0 and p >= 0 and d <= p*p, "ENDPOINT")
                    if x in (-1, 1):
                        k = b4+4*x*b5  # @M25
                        residual = 8*b5*p*p - k*k  # @M26
                        full = 8*b5*(b3-b5) - b4*b4
                        ck(residual == 32*b5*q + full, "SIGN-TEST")  # @M27
                gamma = 8*b5*(b3-b5)-b4*b4  # @M16
                repair = s*s*(s*s-1)*r**18  # @M17
                ck(gamma == 32*a*a*r*r*(source_v(a, s, r)+repair), "ELIMINANT")  # @M18


def witness():
    # Quartic in a, written as a quadratic in y=a*a. Six distinct substitutions
    # exceed degree four and also certify the five specialized beta polynomials.
    for a in range(6):
        y = a*a
        g = 22*y*y+7844*y-524097  # @M19
        h = 37*y*y+11996*y-1542942  # @M20
        ck(3*source_v(a, F(1, 9), -3) == -16*g, "SPECIAL-V1")
        ck(3*source_v(a, F(2, 9), -3) == -14*h, "SPECIAL-V2")
        b = printed(a, F(1, 9), -3)
        spec = (4*(y+205), -40*a, 4*(y*y+804*y+160729), -16*a*(13*y+2849), 296*y)  # @M21
        ck(b == spec, "SPECIAL-BETA")
        ck(printed(a, F(2, 9), -3)[4] == -304*y, "NEGATIVE-RADICAND")  # @M22
        ck(source_v(a, 1, 1) == 0 and source_v(a, 2, 0) == 2*y*y, "SLICES")
    f = lambda y: 22*y*y+7844*y-524097
    h = lambda y: 37*y*y+11996*y-1542942
    ck((f(57), f(58)) == (-5511, 4863), "BRACKET-1")
    ck((h(98), h(99)) == (-11986, 7299), "BRACKET-2")
    # Exact eliminations of radicals: sqrt(2*b5) = 4*a*sqrt(37)
    ck(2*296 == 16*37, "RADICAL")
    ck(6**2 < 37 and 37*12**2 < 73**2 and 58 < 8**2, "ENCLOSURES")  # @M23
    bound = (4*58+820) + 8*(40-4*6) - F(2*(13*57+2849)*12, 73)  # @M24
    ck(bound == F(-20, 73) and bound < 0, "STRICT-SIGNS")
    b1, b2, b3, b4, b5 = printed(1, 1, 1)
    ck((b1, b2, b3, b4, b5) == (8, 8, 24, 32, 8), "HERMITIAN")
    c = 4
    center = b1 + F(b4, 2*c)
    ck(c*c == 2*b5 and (center+b2+c, center-b2-c) == (24, 0), "SHARP")
    ck(printed(1, 1, 0) == (4, 0, 4, 0, 0), "PRIMED")
    # A rational nonroot near the algebraic example; sign test without square roots.
    a, s, r = F(15, 2), F(1, 9), -3
    b1, b2, b3, b4, h = printed(a, s, r)
    for e in (-1, 1):
        pp, qq, dd = pencil(a, s, r, e)
        k = b4+4*e*h
        ck(k < 0 and k*k > 8*h*pp*pp, "TWO-NEGATIVE")  # @M28
    # An independent one-point refutation of the printed eliminant identity.
    a, s, r = 1, 2, 1
    b1, b2, b3, b4, b5 = printed(a, s, r)
    ck(8*b5*(b3-b5)-b4*b4-32*a*a*r*r*source_v(a, s, r) == 384, "MISPRINT")


def run():
    witness()
    identities()


def hygiene(path):
    data = path.read_bytes()
    source = data.decode("ascii")
    ck(data.endswith(b"\n") and b"\r" not in data and not data.startswith(b"#!"), "FORMAT")
    ck(max(map(len, source.splitlines())) <= 115, "WIDTH")
    for node in ast.walk(ast.parse(source)):
        ck(not isinstance(node, (ast.Assert, ast.Div)), "AST")
        ck(not (isinstance(node, ast.Constant) and isinstance(node.value, (float, complex))), "NUMERIC")
    return source


def mutants(path):
    edits = [
        ("2*s**5", "3*s**5"), ("3*s**4", "2*s**4"), ("2*s**3", "3*s**3"), ("8*s**3", "7*s**3"),
        ("2*y*y", "3*y*y"), ("4*y", "5*y"), ("2*a*r", "3*a*r"), ("6*y*s*s", "5*y*s*s"),
        ("4*a*r*r", "5*a*r*r"), ("2*y*r*r", "3*y*r*r"), ("s*r**4", "s*r**3"), ("2*a*b*x", "a*b*x"),
        ("v*t", "v*w"), ("4*v*w", "3*v*w"), ("2*x*x-1", "2*x*x+1"), ("8*b5", "7*b5"),
        ("r**18", "r**17"), ("32*a*a", "16*a*a"), ("7844*y", "7845*y"), ("11996*y", "11995*y"),
        ("13*y+2849", "13*y+2848"), ("-304*y", "-303*y"), ("73**2", "72**2"), ("13*57", "13*58"),
        ("4*x*b5", "3*x*b5"), ("k*k", "2*k*k"), ("32*b5*q", "16*b5*q"), ("k < 0", "k > 0"),
    ]
    src = hygiene(path)
    with tempfile.TemporaryDirectory() as tmp:
        for n, (old, new) in enumerate(edits, 1):
            lines = src.splitlines(True)
            tag = "  # @M" + format(n, "02d") + "\n"
            ids = [i for i, line in enumerate(lines) if line.endswith(tag)]
            ck(len(ids) == 1, "MUTANT-MARK")
            i = ids[0]
            ck(lines[i].count(old) == 1, "MUTANT-SITE")
            lines[i] = lines[i].replace(old, new, 1)
            p = Path(tmp).joinpath("mutant_" + str(n) + ".py")
            p.write_bytes("".join(lines).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run(args + [str(p), "--kernel"], capture_output=True, check=False)
            ck(proc.returncode == 23 and proc.stdout.startswith(b"REJECT:") and not proc.stderr, "MUTANT-KILL")
    return len(edits)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        run()
        if sys.argv[1:] == ["--kernel"]:
            return 0
        ck(not sys.argv[1:], "ARGUMENTS")
        count = mutants(Path(__file__))
        print("PASS: 1225 polynomial nodes; 3675 pencil nodes; two algebraic witnesses; boundary controls.")
        print("PASS: both signed branches below -20/73; " + str(count) + " physical mutants rejected.")
        return 0
    except Failed as err:
        print("REJECT:" + str(err))
        return 23


if __name__ == "__main__":
    sys.exit(main())
