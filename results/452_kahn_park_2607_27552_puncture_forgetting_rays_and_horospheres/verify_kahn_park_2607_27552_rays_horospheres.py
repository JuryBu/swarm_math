"""Exact finite checks accompanying an analytic proof; Python 3.9+, stdlib only."""
import ast
import itertools
import os
from pathlib import Path
from fractions import Fraction as Q
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))


class Failure(Exception):
    pass


def require(cond, name):
    if not cond:
        raise Failure(name)


def matmul(M, N):
    a, b, c, d = M
    e, f, g, h = N
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)


def det(M):
    a, b, c, d = M
    return a*d-b*c


def trace(M):
    return M[0]+M[3]


def quadmul(A, B):
    a, b = A
    c, d = B
    return (a*c+2*b*d, a*d+b*c)


def quadadd(A, B):
    return (A[0]+B[0], A[1]+B[1])


def matvec(M, v):
    a, b, c, d = M
    x, y = v
    return (quadadd(quadmul((a, 0), x), quadmul((b, 0), y)),
            quadadd(quadmul((c, 0), x), quadmul((d, 0), y)))


def rectangle(p, q, y):
    # A simple pillowcase slope lifts to TWO parallel torus cores.
    return 2*(Q(p*p, y)+q*q*y)


def intersection(p, q, r, s):
    return 2*abs(p*s-q*r)


def transfer(q, e_at_start):
    # q = exp(t) is a positive rational sample, not an approximation to exp.
    return Q(e_at_start, q*q)


def walsh(parts, areas):
    return sum(Q(u*u, a) for u, a in zip(parts, areas))


def bound(parts, areas):
    return Q(sum(parts)**2, min(areas))


def center(m, twist):
    if m == 0:
        return 0, abs(twist)
    # Tie convention: the result is (-m/2, m/2].
    # Use the greatest integer <= (m - 2*t)/(2*m).
    k = (m-2*twist)//(2*m)
    return k, twist+k*m


def fold(m, twist):
    return abs(twist) if m == 0 else twist


def powered(t, m, e, k):
    return t+k*e*m


def magnifier(s, h):
    return s//h


def classification(nonzero, peripheral):
    return (nonzero, nonzero, nonzero or peripheral, nonzero or peripheral)


def closure(edges):
    reach = {(j, j) for j in range(4)} | set(edges)
    for k in range(4):
        reach |= {(i, j) for i in range(4) for j in range(4)
                  if (i, k) in reach and (k, j) in reach}
    return reach


def test():
    U = (1, 2, 0, 1)
    V = (1, 0, 2, 1)
    A = matmul(U, V)
    require(A == (5, 2, 2, 1), "pillowcase product")
    require(matmul(A, (1, -2, -2, 5)) == (1, 0, 0, 1), "matrix inverse")
    for M in (U, V, A):
        require(det(M) == 1, "orientation")
        require(tuple(i % 2 for i in M) == (1, 0, 0, 1), "fix four branch points")
    require(trace(A) == 6 and trace(U) == trace(V) == 2, "traces")
    lam = (3, 2)
    mu = (3, -2)
    require(quadmul(lam, mu) == (1, 0), "norm of stretch")
    require(quadadd(quadmul(lam, lam), (1, 0)) == quadmul((6, 0), lam), "char poly")
    require(quadadd(lam, mu) == (6, 0) and 8 < 9, "positive reciprocal pair")
    for sign, root in ((1, lam), (-1, mu)):
        v = ((1, sign), (1, 0))
        require(matvec(A, v) == tuple(quadmul(root, u) for u in v), "eigenvectors")

    cases = 0
    for y in (Q(1, 5), Q(1), Q(9, 2)):
        for z in (Q(1), Q(3, 2), Q(5)):
            yt = y*z*z
            require(rectangle(1, 0, y) == Q(2, y), "two lifts")
            require(rectangle(1, 0, yt) == transfer(z, rectangle(1, 0, y)), "contracted EL")
            require(rectangle(0, 1, yt) == z*z*rectangle(0, 1, y), "transverse EL")
            require(rectangle(1, 0, yt)*rectangle(0, 1, yt) == 4, "sharp extremal duality")
            for p, q, r, s in itertools.product(range(-2, 3), repeat=4):
                val = rectangle(p, q, yt)*rectangle(r, s, yt)-intersection(p, q, r, s)**2
                require(val == 4*(Q(p*r, yt)+q*s*yt)**2, "Gram remainder")
                cases += 1
    sums = 0
    for parts in itertools.product(range(4), repeat=3):
        for areas in ((Q(1, 7), Q(2, 7), Q(4, 7)), (Q(1, 3),)*3):
            exact = walsh(parts, areas)
            upper = bound(parts, areas)
            require(sum(parts)**2 <= exact <= upper, "two Walsh bounds")
            require(exact == sum(Q(x*x)*Q(a.denominator, a.numerator)
                                 for x, a in zip(parts, areas)), "Walsh convention")
            if sum(parts) and sum(bool(x) for x in parts) == 1:
                require(upper*min(areas) == sum(parts)**2, "sharp one-coordinate bound")
            sums += 1
    require(transfer(Q(3, 2), Q(9, 5)) == Q(4, 5), "full-speed normalization")
    centered = 0
    for m in (Q(1, 13), Q(1), Q(7, 3)):
        for t in (Q(-201, 7), Q(-9, 2), Q(0), Q(m, 2), Q(78, 13)):
            k, v = center(m, t)
            require(isinstance(k, int) and 2*abs(v) <= m and v == t+k*m, "integer recentering")
            centered += 1
    require(center(Q(0), Q(-5, 9)) == (0, Q(5, 9)), "closed weight at zero")
    require(fold(0, -8) == 8 and fold(1, -8) == -8, "fold only at zero")
    magnified = 0
    for n in (7, 13, 31, 73, 131):
        m = (Q(2, n), Q(3, n))
        h = m[0]+m[1]
        for s in (Q(1, 3), Q(7, 5), Q(4)):
            k = magnifier(s, h)
            require(k*h <= s < (k+1)*h, "single common exponent")
            qplus = powered(Q(1, n*n), m[0], 1, k)
            qminus = powered(Q(-2, n*n), m[1], -1, k)
            require(qplus == Q(1, n*n)+Q(2*k, n), "positive twist")
            require(qminus == Q(-2, n*n)-Q(3*k, n), "opposite twist")
            require(abs(qplus-Q(2, 5)*s) <= Q(1, n*n)+m[0], "first ray bound")
            require(abs(abs(qminus)-Q(3, 5)*s) <= Q(2, n*n)+m[1], "second folded bound")
            magnified += 1
    primitive = {(0, 1), (1, 0), (1, 2), (2, 3), (3, 2)}
    got = closure(primitive)
    rows = {classification(True, False), classification(False, True), classification(False, False)}
    expected = {(1, 1, 1, 1), (0, 0, 1, 1), (0, 0, 0, 0)}
    require(rows == expected, "three geometric witnesses")
    truth = {(i, j) for i in range(4) for j in range(4)
             if all(not row[i] or row[j] for row in rows)}
    require(got == truth and len(truth) == 12, "whole implication preorder")
    require(set(itertools.product(range(4), repeat=2))-got ==
            {(2, 0), (2, 1), (3, 0), (3, 1)}, "exact failed arrows")
    print("matrix=5,2;2,1 charpoly=X^2-6X+1 eigenvalues=3+-2sqrt(2)")
    print("rectangle_Gram=%d Walsh=%d centered=%d multitwist=%d" %
          (cases, sums, centered, magnified))
    print("states=0000,0011,1111 preorder=12/16 strict_failures=4")


# Physical replacements below apply only in the production prefix.
MUTATIONS = (
    ("a*e+b*g", "a*e-b*g", "pillowcase product"),
    ("c*f+d*h", "c*f-d*h", "pillowcase product"),
    ("1, 2, 0, 1", "1, 1, 0, 1", "pillowcase product"),
    ("1, 0, 2, 1", "1, 0, -2, 1", "pillowcase product"),
    ("a*d-b*c", "a*d+b*c", "orientation"),
    ("M[0]+M[3]", "M[0]-M[3]", "traces"),
    ("a*c+2*b*d", "a*c+b*d", "norm of stretch"),
    ("a*d+b*c", "a*d-b*c", "norm of stretch"),
    ("A[1]+B[1]", "A[1]-B[1]", "positive reciprocal pair"),
    ("lam = (3, 2)", "lam = (3, 1)", "norm of stretch"),
    ("mu = (3, -2)", "mu = (3, 2)", "norm of stretch"),
    ("v = ((1, sign)", "v = ((2, sign)", "eigenvectors"),
    ("return 2*(Q(p*p, y)+q*q*y)", "return Q(p*p, y)+q*q*y", "two lifts"),
    ("q*q*y)", "q*q*y*y)", "sharp extremal duality"),
    ("2*abs(p*s-q*r)", "2*abs(p*s+q*r)", "Gram remainder"),
    ("Q(e_at_start, q*q)", "Q(e_at_start, q)", "contracted EL"),
    ("yt = y*z*z", "yt = y*z", "contracted EL"),
    ("sum(Q(u*u, a)", "sum(Q(u, a)", "two Walsh bounds"),
    ("sum(parts)**2, min(areas)", "sum(parts)**2, max(areas)", "sharp one-coordinate bound"),
    ("(m-2*twist)//(2*m)", "(m+2*twist)//(2*m)", "integer recentering"),
    ("return k, twist+k*m", "return k, twist-k*m", "integer recentering"),
    ("return 0, abs(twist)", "return 0, 0", "closed weight at zero"),
    ("if m == 0 else twist", "if m != 0 else twist", "fold only at zero"),
    ("return t+k*e*m", "return t+k*abs(e)*m", "opposite twist"),
    ("return s//h", "return s//h+1", "single common exponent"),
    ("nonzero, nonzero, nonzero or peripheral",
     "nonzero, nonzero or peripheral, nonzero or peripheral",
     "three geometric witnesses"),
    ("nonzero or peripheral, nonzero or peripheral)",
     "nonzero, nonzero or peripheral)",
     "three geometric witnesses"),
    ("(1, 0), (1, 2), (2, 3)", "(1, 0), (1, 2), (2, 0), (2, 3)", "whole implication preorder"),
    ("(i, k) in reach and (k, j)", "(k, i) in reach and (k, j)", "whole implication preorder"),
    ("(2, 3), (3, 2)}", "(2, 3)}", "whole implication preorder"),
)


def audit_source(data):
    require(b'\r' not in data and data.endswith(b'\n') and data.isascii(), "source encoding")
    tree = ast.parse(data)
    for node in ast.walk(tree):
        require(type(node).__name__ not in ("Div", "Assert"), "prohibited syntax")
        if isinstance(node, ast.Constant):
            require(type(node.value).__name__ != "float", "float literal")


def modes(path):
    for flags in (("-B", "-S"), ("-B", "-S", "-O")):
        run = subprocess.run([sys.executable, *flags, os.fspath(path), "--one"],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        yield run.returncode, run.stdout, run.stderr


def physical():
    data = Path(__file__).read_bytes()
    audit_source(data)
    a, b = modes(Path(__file__))
    require(a == b and a[0] == 0 and not a[2], "unmutated dual-mode equality")
    print(a[1].decode("ascii"), end="")
    marker = "\n# Physical replacements"
    front, back = data.decode("ascii").split(marker, 1)
    with tempfile.TemporaryDirectory() as tmp:
        for num, (old, new, verdict) in enumerate(MUTATIONS, 1):
            require(front.count(old) == 1, "mutation target %d" % num)
            path = Path(tmp).joinpath("mutant_%02d.py" % num)
            changed = front.replace(old, new, 1)+marker+back
            path.write_bytes(changed.encode("ascii"))
            a, b = modes(path)
            expected = ("FAIL "+verdict+"\n").encode("ascii")
            require(a == b and a == (1, expected, b""), "mutant %d %r" % (num, a))
    print("physical_mutations=%d killed_in_both_modes; controls=byte-identical" % len(MUTATIONS))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--one"]:
            test()
        else:
            require(len(sys.argv) == 1, "usage")
            physical()
    except Failure as exc:
        print("FAIL", str(exc))
        sys.exit(1)
