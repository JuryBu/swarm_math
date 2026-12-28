"""Independent exact checks for the positive-circumcylinder referee report.

Run using CPython: python3.9 -B -S [-O] verify_blind_referee_tetrahedron.py
The polynomial tests use sparse formal coefficients, not sampled evaluations.
"""
import ast
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Wrong(Exception):
    pass


def ck(key, result):
    if not result:
        raise Wrong(key)


class P:
    # Monomials are sorted strings of variable names; the unit monomial is "".
    def __init__(self, v=0):
        if isinstance(v, dict):
            self.d = {m: a for m, a in v.items() if a}
        elif isinstance(v, P):
            self.d = v.d
        elif isinstance(v, str):
            self.d = {v: 1}
        else:
            self.d = {"": v} if v else {}

    def __add__(self, v):
        ans = self.d.copy()
        for m, a in P(v).d.items():
            ans[m] = ans.get(m, 0) + a
        return P(ans)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -a for m, a in self.d.items()})

    def __sub__(self, v):
        return self + -P(v)

    def __rsub__(self, v):
        return P(v) + -self

    def __mul__(self, v):
        ans = {}
        for m, a in self.d.items():
            for n, b in P(v).d.items():
                k = "".join(sorted(m + n))
                ans[k] = ans.get(k, 0) + a * b
        return P(ans)

    __rmul__ = __mul__

    def __pow__(self, n):
        res = P(1)
        for _ in range(n):
            res = res * self
        return res

    def __eq__(self, v):
        return self.d == P(v).d


def polynomial():
    x, y, z, h, k = map(P, "xyzhk")
    d, e, f = 1 + x*x, 1 + y*y, 1 + z*z
    n = 1 + x*y  # @n
    b = (x-y)**2  # @dist
    ck("chord", d+e-2*n == b)
    ck("area", d*e-n*n == b)
    ck("jacobian", e-n == y*(y-x) and d-n == -x*(y-x))
    ck("kernel", (e-n)*x+(d-n)*y == 0)
    # Use x=tan(A/2), y=tan(B/2); clear (1+x*x)^2(1+y*y)^2.
    den = d*e
    ss = 4*x*y
    cc = (1-x*x)*(1-y*y)
    trigq = (den*z)**2 + 2*ss*den*z + (2*x*e)**2 + (2*y*d)**2 - den**2
    ck("sine-roots", trigq == (den*z-cc+ss)*(den*z+cc+ss))
    first = (h*d*e+n)**2 * (k*d+1) * (k*e+1)  # @left
    second = (k*d*e+n)**2 * (h*d+1) * (h*e+1)  # @right
    bracket = h*k*d*d*e*e + (h+k-1)*d*e + d+e  # @bracket
    ck("height", first-second == (h-k)*b*bracket)  # @height
    u = d*e*f - d*e - e*f - f*d  # @sum
    restored = d*e + n*u + n*n*f  # @restore
    t = x*y*z
    f1 = t - x + y + z  # @factor1
    f2 = t + x - y + z  # @factor2
    ck("sign", restored == x*y*f1*f2)  # @prefactor
    a, b, c, g, i, j, k, q = map(P, "abcgijkq")
    sq = (a+b)*i + (a+c)*j - 2*a*g*q - (b+c)*k  # @sq
    edge = a*(i+j-2*g*q)  # @edge
    ck("row", sq-edge == b*(i-k)+c*(j-k))
    tree = a*b+a*c+b*c  # @tree
    for a, b, c in permutations((a, b, c)):
        minor = (a+b)*(a+c) - a*a  # @minor
        rank_defect = (a+b)*(a+c) - a*a*g*g  # @rank
        ck("cofactor", minor == tree)
        ck("rank", minor-rank_defect == -a*a*(1-g*g))  # @T
    s, m, l = map(P, "sml")
    area16 = 2*(s*m+m*l+l*s) - s*s - m*m - l*l  # @heron
    cosine = (m+s-l)*(m+l-s)+area16  # @cosine
    ck("heron", cosine == 2*(m*(l+s)-(l-s)**2))  # @shape
    a, b, c, v = map(P, "abcv")
    ck("subtract", c*(v+a*b*(a+b-1))-b*(v+a*c*(a+c-1)) == (c-b)*(v-a*b*c))
    u = 1-a-b-c
    ck("vieta", (a*b*c)+a*b*(u+a+b-1) == 0)


def cross(u, v):
    return tuple(u[(i+1) % 3]*v[(i+2) % 3]-u[(i+2) % 3]*v[(i+1) % 3] for i in range(3))


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def sub(u, v):
    return tuple(a-b for a, b in zip(u, v))


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def witness():
    v = [(49, 63), (26, 52), (5, 25)]  # @vertex
    area = det(sub(v[1], v[0]), sub(v[2], v[0]))
    ck("orientation", area == 390)  # @area
    cen = (65, 0)
    for p in v+[(0, 0)]:
        q = sub(p, cen)
        ck("circle", dot(q, q) == 65**2)  # @radius
    pairs = ((1, 2), (0, 2), (0, 1))
    sides = tuple(dot(sub(v[i], v[j]), sub(v[i], v[j])) for i, j in pairs)
    ck("sides", sides == (1170, 3380, 650))  # @sides
    a = sub(v[0], cen)

    def local(p):
        b = sub(p, cen)
        return F(dot(a, b), 4225), F(det(a, b), 4225)

    x, y = local(v[1])
    u = F(1+x, y)
    x, y = local(v[2])
    w = F(1+x, y)
    x, y = local((0, 0))
    t = F(y, 1+x)
    abc = [F(dot(p, p), 130**2) for p in v]
    h0, h1 = F(130, 130**2), F(49*130, 130**2)
    ck("root-witness", h0+h1 == 1-sum(abc) and h0*h1 == abc[0]*abc[1]*abc[2])
    ck("chart", (u, w, t) == (5, 2, F(7, 9)))  # @chart
    cubic = (u+w)*t**3 + 3*(u*w-1)*t*t - 3*(u+w)*t - u*w + 1  # @cubic
    ck("cubic", cubic == F(-4160, 729))
    norms = ((6500, 3510, 780), (12740, 9750, 7020))  # @norms
    nums = ((1560, 1950, 4680), (7800, 8190, 10920))  # @nums
    target = (F(8, 9), F(3, 4), F(24, 25))  # @target
    normals = ((81, -80, 375), (405, -336, 875))  # @normal
    raw = []
    for k, h in enumerate((130, 49*130)):
        ck("heights", F(h, 65**2) == (1, 49)[k]*F(2, 65))  # @hscale
        ds = tuple(h+dot(p, p) for p in v)
        ck("norms", ds == norms[k])
        dq, dh = [], []
        for ix, (i, j) in enumerate(pairs):
            a, b = ds[i], ds[j]
            n = h+dot(v[i], v[j])
            ab = a*b
            p, q = v[i][1], v[j][1]
            ck("nums", n == nums[k][ix] and n > 0)
            ck("angles", F(n*n, ab) == target[ix])
            # Differentiate numerator and denominator independently (quotient rule).
            dq.append(F(-2*n*(p+q)*ab + 2*n*n*(p*b+q*a), ab*ab))  # @dq
            dh.append(F(2*n*ab - n*n*(a+b), ab*ab))  # @dh
        raw.append(cross(dq, dh))
        scale = F(raw[k][0], normals[k][0])
        ck("normal", scale != 0 and raw[k] == tuple(scale*c for c in normals[k]))
    ck("cross", cross(*normals) == (56000, 81000, 5184))  # @cross
    ck("transverse", cross(*raw) != (0, 0, 0))


def boundaries():
    for s, m, l, expected in ((1, 1, 3, 0), (3, 8, 15, 0), (4, 4, 11, -1), (4, 4, 13, 1)):
        d = (l-s)**2-m*(l+s)  # @cut
        area = 4*s*m-(s+m-l)**2
        ck("cut", area > 0 and (d > 0)-(d < 0) == expected)
    # Angles measured in units of pi/180. Exhaustive ordered triples on this mesh.
    for a in range(1, 61):
        for b in range(a, (180-a)//2+1):
            c = 180-a-b
            low = min(2*p+q for p, q, _ in permutations((2*a, 2*b, 2*c)))  # @gaps
            ck("gaps", low == 4*a+2*b and (low < 180) == (c-a > 90))
    v = lambda s: F(1, 1+s*s)
    a, b, c = v(3), v(-3), v(4)
    u, w = 1-a-b-c, a*b*c
    ck("equal", a == b and b != c and u > 0 and u*u > 4*w)
    for i, j in ((a, b), (b, c), (c, a)):
        ck("equal-vieta", w+i*j*(u+i+j-1) == 0)
    n = a*b*(1-3*3)  # @mixed
    ck("mixed", w+u*n+n*n < 0)
    for x, y, z in permutations((3, 4, 5)):
        ck("short-arcs", F(1, x*y)+F(1, y*z)+F(1, z*x) < 1)
        n = v(x)*v(y)*(1+x*y)
        w = v(x)*v(y)*v(z)
        u = 1-v(x)-v(y)-v(z)
        ck("signed-case", u > 0 and u*u > 4*w and w+u*n+n*n > 0)
    # Exactly right sight angle at one ordinary height; no other height shares zero.
    a, b = v(2), v(-2)
    n = a*b*(1+2*(-2))
    h = F(3, 25)  # @rightangle
    ck("right", h+n == 0 and F(4, 25)+n > 0)
    # Algebraic rank-one pencil with right angles/zero component, even without positivity of rays.
    a, b, c = -1, 1, 3
    ck("right-rank", (a+b)*(a+c) == 0 and a*b+a*c+b*c == -1)
    # Equality U=2*sqrt(V), slopes (2,3,1): reciprocal-pair sum equals one.
    a, b, c = v(2), v(3), v(1)
    u, w = 1-a-b-c, a*b*c
    ck("double", u > 0 and u*u == 4*w)
    ck("vertex", F(1, 1+3) < F(2, 2+3))  # @vertexheight
    ck("antipode", 1-v(0)-v(2)-v(3) < 0)


# (tag of a single source line, unambiguous old substring, replacement, expected failed math check)
EDITS = (
    ("n", "+", "-", "chord"),
    ("dist", "-", "+", "chord"),
    ("left", "k*d+1", "k*d-1", "height"),
    ("right", "h*e+1", "h*e-1", "height"),
    ("bracket", "h+k-1", "h+k+1", "height"),
    ("height", "h-k", "k-h", "height"),
    ("sum", "- f*d", "+ f*d", "sign"),
    ("restore", "n*u", "n*n*u", "sign"),
    ("factor1", "- x", "+ x", "sign"),
    ("factor2", "- y", "+ y", "sign"),
    ("prefactor", "x*y*", "x*x*", "sign"),
    ("sq", "- 2", "+ 2", "row"),
    ("edge", "i+j", "i-j", "row"),
    ("tree", "+b*c", "-b*c", "cofactor"),
    ("minor", "- a*a", "+ a*a", "cofactor"),
    ("rank", "- a*a", "+ a*a", "rank"),
    ("T", "1-g*g", "1+g*g", "rank"),
    ("heron", "2*", "3*", "heron"),
    ("cosine", "m+s-l", "m+s+l", "heron"),
    ("shape", "l-s", "l+s", "heron"),
    ("vertex", "49", "48", "orientation"),
    ("area", "390", "-390", "orientation"),
    ("radius", "65", "64", "circle"),
    ("sides", "1170", "1169", "sides"),
    ("chart", "7, 9", "9, 7", "chart"),
    ("cubic", "- u*w", "+ u*w", "cubic"),
    ("norms", "7020", "7019", "norms"),
    ("nums", "8190", "8191", "nums"),
    ("target", "24, 25", "23, 25", "angles"),
    ("normal", "-336", "336", "normal"),
    ("hscale", "2, 65", "1, 65", "heights"),
    ("dq", "p+q", "p-q", "normal"),
    ("dh", "a+b", "a-b", "normal"),
    ("cross", "5184", "5185", "cross"),
    ("cut", "l+s", "l-s", "cut"),
    ("gaps", "2*p+q", "p+2*q+1", "gaps"),
    ("mixed", "1-3*3", "1+3*3", "mixed"),
    ("rightangle", "3, 25", "4, 25", "right"),
    ("vertexheight", "<", ">", "vertex"),
)


def math_run():
    polynomial()
    witness()
    boundaries()


def flags():
    f = sys.flags
    if (f.dont_write_bytecode, f.no_site) != (1, 1) or f.optimize not in (0, 1):
        raise SystemExit("use -B -S with optional -O")
    return f.optimize


def parent(src):
    data = src.read_bytes()
    st = data.decode("ascii")
    if b"\r" in data or not st.endswith("\n") or st.startswith("#!") or max(map(len, st.splitlines())) > 115:
        raise SystemExit("source format")
    for t in ast.walk(ast.parse(st)):
        if isinstance(t, (ast.Assert, ast.Div)) or (isinstance(t, ast.Constant) and isinstance(t.value, float)):
            raise SystemExit("source arithmetic")
    if ("bit" + "_count") in st:
        raise SystemExit("source token")
    math_run()
    opt = flags()
    cmd = [sys.executable, "-B", "-S"] + (["-O"] if opt else [])
    with tempfile.TemporaryDirectory() as td:
        dest = Path(td).joinpath("mutant.py")
        for name, old, new, err in EDITS:
            lines = st.splitlines(keepends=True)
            ix, = (i for i, line in enumerate(lines) if line.rstrip().endswith("  # @"+name))
            if lines[ix].count(old) != 1:
                raise SystemExit("bad mutation target "+name)
            lines[ix] = lines[ix].replace(old, new)
            dest.write_bytes("".join(lines).encode("ascii"))
            p = subprocess.run(cmd+[str(dest), "--child", str(opt)], capture_output=True, timeout=30)
            if (p.returncode, p.stdout, p.stderr) != (73, ("MATH_FAIL:"+err+"\n").encode("ascii"), b""):
                raise SystemExit("mutant not killed correctly: "+name+" "+repr((p.returncode, p.stdout, p.stderr)))
    print("POLYNOMIALS=PASS WITNESS=PASS BOUNDARIES=PASS")
    print("CROSS=(56000,81000,5184) MUTANTS=%d/%d" % (len(EDITS), len(EDITS)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        if sys.argv[2:] != [str(flags())]:
            raise SystemExit("child flags")
        try:
            math_run()
        except Wrong as exc:
            print("MATH_FAIL:"+str(exc))
            raise SystemExit(73)
    elif len(sys.argv) == 1:
        parent(Path(__file__))
    else:
        raise SystemExit("arguments")
